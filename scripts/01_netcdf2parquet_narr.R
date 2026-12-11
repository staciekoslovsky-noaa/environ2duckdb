# Environmental data: process NetCDF files to Parquet for DuckDB analysis

## MUST get through step 2 before running the code!

# -------------------------
# Install packages
# -------------------------

# repo_line <- 'options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/jammy/latest"))'
# writeLines(repo_line, "~/.Rprofile")
# Restart R session to lock in Rprofile changes
# Session -> Restart R or Ctrl+Shift+F10

# For netcdf and raster package (in terminal):
#sudo apt update
#sudo apt install r-cran-ncdf4
#sudo apt-get install libgdal-dev libgeos-dev libproj-dev libsqlite3-dev

# install.packages("terra", repos = "https://rspatial.r-universe.dev")
# install.packages("raster")
# remotes::install_version("raster", version = "3.6-26")

library(ncdf4)
library(raster)
library(lubridate)
library(arrow)
library(dplyr)
library(tidyr)

# -------------------------
# Mount the bucket, if using Linux
# -------------------------

# In the terminal, run: bash scripts/00_mount_bucket_folder.sh

# -------------------------
# Configuration
# -------------------------

# Variables
dataset <- "narr_vwnd"
datatype <- "vwnd" # "air" for air2m and airsfc
years <- c(2025)   # use 2020 or c(2020, 2021, 2022) or c(2004:2025)

# To check variable name for a datatype, if needed
# nc <- ncdf4::nc_open(file)
# names(nc$var)
# print(nc)
# ncdf4::nc_close(nc)

# input_dir <- "~/environ/01_source/narr_acpcp" # mounted bucket location
# output_root <- "~/environ/02_parquet/narr_acpcp" # parquet output root

input_dir <- paste0("P:/environ/01_source/", dataset)
output_root <- paste0("P:/environ/02_parquet/", dataset)
replace_output <- FALSE # only assign TRUE needing to start over from scratch for a variable

sample_date <- as.POSIXct("2025-04-15 12:00:00", tz = "UTC") # for evaluating data before running
check_date <- as.POSIXct("2025-08-15 12:00:00", tz = "UTC") # for evaluating data before running
run_preview <- TRUE
run_processing <- TRUE
chunk_size <- 500L

# -------------------------
# Target grid
# -------------------------

target_resolution <- 25067.53

target_raster <- terra::rast(
  ncols = round((1900000 - (-5000000)) / target_resolution),
  nrows = round((4000000 - 300000) / target_resolution),
  xmin = -5000000,
  xmax = 1900000,
  ymin = 300000,
  ymax = 4000000,
  crs = "EPSG:3338"
)

grid_xy <- terra::xyFromCell(
  target_raster,
  seq_len(terra::ncell(target_raster))
)

grid_df <- data.frame(
  cell_id = seq_len(nrow(grid_xy)),
  x = grid_xy[, 1],
  y = grid_xy[, 2],
  crs_epsg = 3338
)

# -------------------------
# Prepare workspace
# -------------------------

if(replace_output == TRUE) {
  unlink(output_root, recursive = TRUE)
}

grid_dir <- file.path(output_root, "grid")
env_dir <- file.path(output_root, "env")

dir.create(grid_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(env_dir, recursive = TRUE, showWarnings = FALSE)

grid_path <- file.path(grid_dir, "grid_3338.parquet")
arrow::write_parquet(grid_df, grid_path)
message("Wrote grid table: ", grid_path)

# -------------------------
# Helpers
# -------------------------

parse_nc_time <- function(time_vals, time_units) {
  if (length(time_units) != 1L || is.na(time_units) ||
      !grepl("since", time_units, ignore.case = TRUE)) {
    stop("Unrecognized or missing NetCDF time units: ", time_units)
  }

  time_origin <- sub("^.*since\\s+", "", time_units, ignore.case = TRUE)
  origin <- as.POSIXct(time_origin, tz = "UTC")

  if (is.na(origin)) {
    stop("Could not parse NetCDF time origin: ", time_origin)
  }

  if (grepl("second", time_units, ignore.case = TRUE)) {
    origin + time_vals
  } else if (grepl("minute", time_units, ignore.case = TRUE)) {
    origin + time_vals * 60
  } else if (grepl("day", time_units, ignore.case = TRUE)) {
    origin + time_vals * 86400
  } else {
    origin + time_vals * 3600
  }
}

get_missing_values <- function(nc, variable) {
  markers <- numeric()

  for (attribute in c("_FillValue", "missing_value")) {
    att <- ncdf4::ncatt_get(nc, variable, attribute)
    if (isTRUE(att$hasatt) && is.numeric(att$value)) {
      markers <- c(markers, as.numeric(att$value))
    }
  }

  unique(markers[is.finite(markers)])
}

clean_netcdf_slice <- function(source_layer, missing_values = numeric()) {
  values <- terra::values(source_layer, mat = FALSE)

  # Covers the NARR marker observed in the sample as well as file attributes.
  is_missing <- !is.finite(values) | values < -1e30

  for (marker in missing_values) {
    is_missing <- is_missing | (!is.na(values) & values == marker)
  }

  values[is_missing] <- NA_real_

  if (!any(is.finite(values))) {
    stop("Source slice has no valid values.")
  }

  terra::setValues(terra::rast(source_layer), values)
}

project_clean_slice <- function(source_layer, target, missing_values = numeric()) {
  cleaned <- clean_netcdf_slice(source_layer, missing_values)

  source_path <- tempfile(fileext = ".tif")
  on.exit(unlink(source_path), add = TRUE)

  terra::writeRaster(
    cleaned,
    source_path,
    overwrite = TRUE,
    wopt = list(datatype = "FLT8S", NAflag = -9999)
  )

  source_check <- terra::rast(source_path)
  source_values <- terra::values(cleaned, mat = FALSE)
  reread_values <- terra::values(source_check, mat = FALSE)

  if (!identical(is.na(source_values), is.na(reread_values))) {
    stop("NoData mask changed while writing the temporary GeoTIFF.")
  }

  projected <- terra::project(
    source_check,
    target,
    method = "bilinear"
  )

  projected_values <- terra::values(projected, mat = FALSE)

  if (any(projected_values < -1e30, na.rm = TRUE) ||
      any(projected_values == -9999, na.rm = TRUE)) {
    stop("Projected slice contains a missing-value sentinel.")
  }

  if (!any(is.finite(projected_values))) {
    stop("Projected slice has no valid values.")
  }

  projected
}

raster_to_env_table <- function(r, timestamp, time_index, dataset_name,
                                source_file, cell_ref, target) {
  if (terra::nlyr(r) != 1L) {
    stop("Expected a single-layer projected raster.")
  }

  if (!terra::compareGeom(r, target, stopOnError = FALSE)) {
    stop("Projected raster does not match the target grid.")
  }

  if (nrow(cell_ref) != terra::ncell(r) ||
      !identical(cell_ref$cell_id, seq_len(terra::ncell(r)))) {
    stop("cell_ref must contain all target cells in cell_id order.")
  }

  values <- terra::values(r, mat = FALSE)

  if (any(values < -1e30, na.rm = TRUE)) {
    stop("Raster contains a missing-value sentinel; refusing to write it.")
  }

  out <- cell_ref |>
    dplyr::mutate(value = values) |>
    dplyr::filter(!is.na(value), is.finite(value)) |>
    dplyr::mutate(
      dataset = dataset_name,
      timestamp = timestamp,
      time_index = time_index,
      source_file = source_file,
      year = lubridate::year(timestamp),
      month = lubridate::month(timestamp),
      day = lubridate::day(timestamp),
      hour = lubridate::hour(timestamp)
    ) |>
    dplyr::select(
      dataset, year, month, day, hour, timestamp, time_index,
      cell_id, x, y, value, source_file
    )

  if (nrow(out) == 0L) return(NULL)
  out
}

write_chunk <- function(rows, file_base, part_idx) {
  out_path <- file.path(
    env_dir,
    paste0(
      tools::file_path_sans_ext(file_base),
      "_part", sprintf("%03d", part_idx), ".parquet"
    )
  )

  if (file.exists(out_path)) {
    stop("Output already exists; use a new output directory: ", out_path)
  }

  arrow::write_parquet(dplyr::bind_rows(rows), out_path)
  message("Wrote: ", out_path)
}

read_file_metadata <- function(file, variable) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  if (!(variable %in% names(nc$var))) {
    stop("Variable '", variable, "' not found in ", basename(file))
  }
  if (!("time" %in% names(nc$dim)) && !("time" %in% names(nc$var))) {
    stop("No time coordinate found in ", basename(file))
  }

  time_units <- ncdf4::ncatt_get(nc, "time", "units")
  if (!isTRUE(time_units$hasatt)) {
    stop("Time units are missing in ", basename(file))
  }

  times <- parse_nc_time(
    ncdf4::ncvar_get(nc, "time"),
    time_units$value
  )

  list(
    times = times,
    missing_values = get_missing_values(nc, variable)
  )
}

# -------------------------
# Find input files
# -------------------------

files <- list.files(
  input_dir,
  pattern = "\\.nc$",
  full.names = TRUE,
  recursive = TRUE
)

file_years <- vapply(files, function(path) {
  match <- regexpr("20[0-9]{2}", basename(path))
  if (match[1] < 0L) return(NA_integer_)
  as.integer(regmatches(basename(path), match))
}, integer(1))

files <- files[!is.na(file_years) & file_years %in% years]

if (length(files) == 0L) {
  stop("No NetCDF files found for requested years in: ", input_dir)
}

# -------------------------
# Preview one sample date
# -------------------------

if (run_preview) {
  sample_file <- files[[1]]
  metadata <- read_file_metadata(sample_file, datatype)
  sample_times <- metadata$times

  if (length(sample_times) == 0L || anyNA(sample_times)) {
    stop("Invalid or missing time values in ", basename(sample_file))
  }

  sample_idx <- which.min(abs(as.numeric(
    difftime(sample_times, sample_date, units = "secs")
  )))

  src <- terra::rast(sample_file, subds = datatype)

  if (!nzchar(terra::crs(src))) {
    stop("Source CRS is missing; inspect the NetCDF projection metadata.")
  }
  if (terra::nlyr(src) != length(sample_times)) {
    stop("NetCDF layer count does not match time count in ", basename(sample_file))
  }

  preview_native <- clean_netcdf_slice(
    src[[sample_idx]],
    metadata$missing_values
  )
  preview_target <- project_clean_slice(
    src[[sample_idx]],
    target_raster,
    metadata$missing_values
  )

  message(
    "Previewing ", basename(sample_file), " at ",
    format(sample_times[sample_idx], tz = "UTC")
  )
  message("Source CRS: ", terra::crs(src))
  print(terra::ext(src))

  old_par <- par(mfrow = c(1, 2))
  terra::plot(preview_native, main = "Native grid")
  terra::plot(preview_target , main = "Target grid")
  par(old_par)

  target_values <- terra::values(preview_target, mat = FALSE)
  message(
    "Projected sample range: ",
    paste(range(target_values, na.rm = TRUE), collapse = " to ")
  )
}

# -------------------------
# Process files
# -------------------------

if (run_processing) {
    for (file in files) {
    file_base <- basename(file)
    message("Processing: ", file_base)

    metadata <- read_file_metadata(file, datatype)
    times <- metadata$times

    src <- terra::rast(file, subds = datatype)

    if (!nzchar(terra::crs(src))) {
      stop("Source CRS is missing; inspect the NetCDF projection metadata: ", file)
    }
    if (terra::nlyr(src) != length(times)) {
      stop("NetCDF layer count does not match time count in ", file_base)
    }

    chunk_rows <- list()
    part_idx <- 1L

    for (t_idx in seq_len(terra::nlyr(src))) {
      message("  time slice ", t_idx, " / ", terra::nlyr(src))

      r_proj <- project_clean_slice(
        src[[t_idx]],
        target_raster,
        metadata$missing_values
      )

      slice_df <- raster_to_env_table(
        r = r_proj,
        timestamp = times[t_idx],
        time_index = t_idx,
        dataset_name = dataset,
        source_file = file_base,
        cell_ref = grid_df,
        target = target_raster
      )

      if (!is.null(slice_df)) {
        chunk_rows[[length(chunk_rows) + 1L]] <- slice_df
      }

      if (length(chunk_rows) >= chunk_size) {
        write_chunk(chunk_rows, file_base, part_idx)
        chunk_rows <- list()
        part_idx <- part_idx + 1L
      }
    }

    if (length(chunk_rows) > 0L) {
      write_chunk(chunk_rows, file_base, part_idx)
    }
  }
} else {
  message(
    "Preview only; processing is disabled. After checking the preview, ",
    "set run_processing <- TRUE to process the files."
  )
}


# -------------------------
# Check a date in the Parquet output
# -------------------------
if (run_processing) {
  check_rows <- arrow::open_dataset(env_dir, format = "parquet") |>
  dplyr::filter(timestamp == check_date) |>
  dplyr::select(dataset, cell_id, x, y, value) |>
  dplyr::collect()

  if (nrow(check_rows) == 0L) {
    stop("No Parquet rows found for check_date: ", check_date)
  }

  if (anyNA(check_rows$cell_id) ||
      anyDuplicated(check_rows$cell_id) ||
      any(check_rows$cell_id < 1 |
          check_rows$cell_id > terra::ncell(target_raster) |
          check_rows$cell_id != floor(check_rows$cell_id))) {
    stop("Invalid or duplicate cell IDs in the selected Parquet rows.")
  }

  if (anyNA(check_rows$dataset) || any(check_rows$dataset != dataset)) {
    stop("Selected rows contain an unexpected dataset.")
  }

  # Check that the stored coordinates agree with this target grid.
  expected_xy <- terra::xyFromCell(target_raster, check_rows$cell_id)
  if (any(!is.finite(check_rows$x)) || any(!is.finite(check_rows$y)) ||
      any(abs(check_rows$x - expected_xy[, 1]) > 0.001) ||
      any(abs(check_rows$y - expected_xy[, 2]) > 0.001)) {
    stop("Parquet cell coordinates do not match target_raster.")
  }

  if (any(!is.finite(check_rows$value)) ||
      any(check_rows$value < -1e30)) {
    stop("Selected rows contain invalid values or missing-value sentinels.")
  }

  check_values <- rep(NA_real_, terra::ncell(target_raster))
  check_values[check_rows$cell_id] <- check_rows$value

  check_raster <- terra::setValues(terra::rast(target_raster), check_values)

  message("Rows plotted: ", nrow(check_rows))
  message("Stored value range: ", paste(range(check_rows$value), collapse = " to "))

  # View data output
  terra::plot(
    check_raster,
    main = paste("Parquet value:", format(check_date, tz = "UTC"))
  )

}
