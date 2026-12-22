# SPADE modern analysis, stage 1: inspect inputs and build ERA5 climatologies
# Add source('SPADE_analysis_stage1.R') near the top of your existing _targets.R
# and append the targets in spade_analysis_targets() to its existing list.
# Does not change existing acquisition targets or download anything.
# Packages: targets, terra, sf (already used in the acquisition pipeline)

spade_hwsd_inspect <- function(raster_files, database_files) {
  raster_candidates <- raster_files[grepl(
    '\\.(tif|tiff|bil|img|vrt)$',
    raster_files,
    ignore.case = TRUE
  )]
  database_candidates <- database_files[grepl(
    '\\.(mdb|accdb|sqlite|db|csv|dbf|gpkg)$',
    database_files,
    ignore.case = TRUE
  )]
  if (!length(raster_candidates)) {
    stop('No recognized HWSD mapping raster: inspect hwsd_raster_files')
  }
  if (!length(database_candidates)) {
    stop('No recognized HWSD attribute file: inspect hwsd_db_files')
  }
  r <- terra::rast(raster_candidates[1])
  # Inspect without loading the global raster into memory.
  list(
    raster = data.frame(
      file = raster_candidates[1],
      nrow = terra::nrow(r),
      ncol = terra::ncol(r),
      nlyr = terra::nlyr(r),
      crs = terra::crs(r),
      names = paste(names(r), collapse = ';')
    ),
    database_files = data.frame(
      file = database_candidates,
      extension = tolower(tools::file_ext(database_candidates))
    ),
    all_raster_files = raster_candidates
  )
}

spade_extract_era5 <- function(zip_file) {
  output_dir <- file.path(
    "data/raw/era5/extracted",
    tools::file_path_sans_ext(basename(zip_file))
  )

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  files <- unzip(
    zip_file,
    exdir = output_dir
  )

  nc_files <- files[
    grepl("\\.nc$", files, ignore.case = TRUE)
  ]

  if (!length(nc_files)) {
    stop("No NetCDF files found in: ", zip_file)
  }

  normalizePath(nc_files)
}

spade_era5_inspect <- function(files) {
  files <- unlist(files, use.names = FALSE)

  if (!length(files) || !all(file.exists(files))) {
    stop("ERA5 NetCDF files missing")
  }

  dplyr::bind_rows(lapply(files, function(file) {
    s <- tryCatch(
      terra::sds(file),
      error = function(e) NULL
    )

    if (!is.null(s) && length(s) > 0) {
      return(data.frame(
        file = file,
        variable = names(s),
        layers = vapply(
          seq_along(s),
          function(i) as.integer(terra::nlyr(s[i])),
          integer(1)
        )
      ))
    }

    r <- terra::rast(file)

    data.frame(
      file = file,
      variable = paste(names(r), collapse = ";"),
      layers = terra::nlyr(r)
    )
  }))
}

spade_month_days <- function(year) {
  start <- as.Date(sprintf('%04d-%02d-01', year, 1:12))
  next_month <- as.Date(format(start + 32, '%Y-%m-01'))
  as.integer(next_month - start)
}

spade_pick_variable <- function(file, candidates) {
  s <- tryCatch(terra::sds(file), error = function(e) NULL)
  if (!is.null(s) && length(s) > 0) {
    idx <- which(tolower(names(s)) %in% tolower(candidates))
    if (length(idx) != 1L) {
      stop(
        'Cannot uniquely identify variable ',
        paste(candidates, collapse = '/'),
        ' in ',
        file,
        '. Inspect era5_inventory.'
      )
    }
    return(terra::rast(s[idx]))
  }
  stop(
    'ERA5 NetCDF has no identifiable subdatasets: ',
    file,
    '. Inspect era5_inventory and adapt spade_pick_variable().'
  )
}

spade_era5_annual <- function(
  files,
  year,
  region = NULL,
  output_dir = "data/processed/era5/annual"
) {
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Identify the two NetCDF files
  temp_file <- files[
    grepl("avgua", basename(files))
  ]

  prec_file <- files[
    grepl("avgad", basename(files))
  ]

  stopifnot(
    length(temp_file) == 1L,
    length(prec_file) == 1L
  )

  # Read monthly ERA5 rasters
  temp <- terra::rast(
    temp_file,
    subds = "t2m"
  )

  prec <- terra::rast(
    prec_file,
    subds = "tp"
  )

  stopifnot(
    terra::nlyr(temp) == 12L,
    terra::nlyr(prec) == 12L
  )

  # Days per month, including leap years
  dates <- as.Date(
    sprintf("%d-%02d-01", year, 1:12)
  )

  next_month <- as.Date(
    format(dates + 32, "%Y-%m-01")
  )

  days <- as.integer(next_month - dates)

  # Annual mean temperature, Kelvin to Celsius
  temperature <- terra::app(
    temp * days,
    sum
  ) /
    sum(days) -
    273.15

  # Annual precipitation, metres/day to mm/year
  precipitation <- terra::app(
    prec * days,
    sum
  ) *
    1000

  names(temperature) <- "temperature_c"
  names(precipitation) <- "precipitation_mm"

  # Unique output filename for each region and year
  label <- if (is.null(region)) {
    sprintf("era5_%d.tif", year)
  } else {
    sprintf("era5_%s_%d.tif", region, year)
  }

  output <- file.path(
    output_dir,
    label
  )

  # Write both annual variables
  terra::writeRaster(
    c(temperature, precipitation),
    output,
    overwrite = TRUE
  )

  if (!file.exists(output)) {
    stop(
      "Annual ERA5 raster was not created: ",
      output
    )
  }

  normalizePath(output)
}

spade_era5_climatology <- function(
  files,
  output = "data/processed/era5/climatology_1991_2020.tif"
) {
  if (length(files) != 30L) {
    stop("Expected 30 annual ERA5 files")
  }

  rasters <- lapply(files, terra::rast)

  if (
    any(
      vapply(
        rasters,
        terra::nlyr,
        numeric(1)
      ) !=
        2L
    )
  ) {
    stop("Annual rasters must have two bands")
  }

  # Combine annual temperature layers
  temp <- terra::rast(
    lapply(rasters, function(x) x[[1]])
  )

  # Combine annual precipitation layers
  prec <- terra::rast(
    lapply(rasters, function(x) x[[2]])
  )

  # Calculate 30-year climatological means
  temperature <- terra::app(
    temp,
    mean,
    na.rm = FALSE
  )

  precipitation <- terra::app(
    prec,
    mean,
    na.rm = FALSE
  )

  out <- c(temperature, precipitation)

  names(out) <- c(
    "temperature_c",
    "precipitation_mm_year"
  )

  dir.create(
    dirname(output),
    recursive = TRUE,
    showWarnings = FALSE
  )

  terra::writeRaster(
    out,
    output,
    overwrite = TRUE
  )

  output
}

# Do not automatically run the climatology until NetCDF metadata is inspected.
# After verifying the CDS product units and subdatasets, enable the commented targets.
spade_analysis_targets <- function() {
  list(
    targets::tar_target(
      hwsd_schema,
      spade_hwsd_inspect(hwsd_raster_files, hwsd_db_files)
    ),
    tar_target(
      era5_inventory,
      spade_era5_inspect(era5_extracted)
    ),
    tar_target(
      ecoregion_schema,
      {
        x <- sf::st_drop_geometry(ecoregions)

        data.frame(
          field = names(x),
          type = vapply(
            x,
            function(z) class(z)[1],
            character(1)
          )
        )
      }
    )
  )
}

# Once verified, add to your target list (outside this function):
# tar_target(era5_annual_file,
#   spade_era5_annual(era5_file, era5_year),
#   pattern = map(era5_file, era5_year), format = 'file'),
# tar_target(era5_climatology_file,
#   spade_era5_climatology(era5_annual_file), format = 'file')
