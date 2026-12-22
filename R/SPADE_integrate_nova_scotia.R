# SPADE modern integration: Nova Scotia pilot
# Dependencies: terra, sf, dplyr, targets
# Source this file from _targets.R, then append spade_ns_targets() to the target list.
# Existing objects/targets expected: soil_properties, hwsd_schema,
# era5_climatology_file, ecoregions.

spade_ns_extent <- function() terra::ext(-67, -59, 43, 48)

spade_ns_soil <- function(
  hwsd_file,
  properties,
  output = 'data/processed/pilot/ns_soil.tif'
) {
  stopifnot(all(
    c(
      'HWSD2_SMU_ID',
      'organic_carbon',
      'ph',
      'texture_rank',
      'eligible_fraction'
    ) %in%
      names(properties)
  ))
  if (anyDuplicated(properties$HWSD2_SMU_ID)) {
    stop('Duplicate HWSD mapping-unit IDs')
  }
  ids <- terra::crop(terra::rast(hwsd_file), spade_ns_extent())
  if (terra::ncell(ids) == 0) {
    stop('No HWSD cells in Nova Scotia pilot extent')
  }
  lookup <- as.data.frame(properties)
  props <- c('organic_carbon', 'ph', 'texture_rank', 'eligible_fraction')
  layers <- lapply(props, function(name) {
    pairs <- as.matrix(lookup[, c('HWSD2_SMU_ID', name)])
    # A missing lookup result must remain NA, not be mapped to a zero.
    terra::classify(ids, rcl = pairs, others = NA)
  })
  result <- Reduce(c, layers)
  names(result) <- props
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(
    result,
    output,
    overwrite = TRUE,
    wopt = list(gdal = c('COMPRESS=DEFLATE'))
  )
  output
}

spade_ns_integrate <- function(
  soil_file,
  climate_file,
  output = 'data/processed/pilot/ns_environment.tif'
) {
  soil <- terra::rast(soil_file)
  climate <- terra::rast(climate_file)
  required <- c('organic_carbon', 'ph', 'texture_rank', 'eligible_fraction')
  if (!all(required %in% names(soil))) {
    stop('Unexpected soil raster bands')
  }
  if (!all(c('temperature_c', 'precipitation_mm_year') %in% names(climate))) {
    stop('Unexpected climate raster bands')
  }
  # Crop with buffer for bilinear interpolation at the study-area boundary.
  # Project to the fine soil grid, interpolating climate ONLY.
  climate <- terra::crop(climate, terra::ext(-69, -57, 41, 50))
  climate_fine <- terra::project(climate, soil, method = 'bilinear')
  # Fraction of each raster cell occupied by eligible mineral soil.
  fraction <- soil[['eligible_fraction']]
  if (
    terra::global(fraction < 0 | fraction > 1, 'sum', na.rm = TRUE)[1, 1] > 0
  ) {
    stop('Eligible fractions outside [0,1]')
  }
  area <- terra::cellSize(soil[[1]], unit = 'm')
  eligible_area <- area * fraction
  names(eligible_area) <- 'eligible_area_m2'
  result <- c(soil, climate_fine, eligible_area)
  # Ensure fully excluded cells cannot enter environmental summaries.
  result <- terra::ifel(fraction > 0, result, NA)
  names(result) <- c(
    required,
    'temperature_c',
    'precipitation_mm_year',
    'eligible_area_m2'
  )
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(
    result,
    output,
    overwrite = TRUE,
    wopt = list(gdal = c('COMPRESS=DEFLATE'))
  )
  output
}

spade_ns_ecoregion_stats <- function(
  environment_file,
  ecoregions,
  output = 'data/processed/pilot/ns_ecoregion_stats.csv'
) {
  env <- terra::rast(environment_file)
  eco <- sf::st_as_sf(ecoregions)

  key <- intersect(
    c("eco_code", "ECO_CODE", "ECO_ID", "Eco_Code"),
    names(eco)
  )[1]

  if (is.na(key)) {
    stop("No recognizable ecoregion identifier")
  }

  # Transform to WGS84
  eco <- sf::st_transform(eco, 4326)

  # Repair invalid geometries
  eco <- sf::st_make_valid(eco)

  # Keep polygon geometries
  eco <- sf::st_collection_extract(
    eco,
    "POLYGON",
    warn = FALSE
  )

  # Dissolve polygons sharing an ecoregion identifier
  eco <- eco |>
    dplyr::group_by(.data[[key]]) |>
    dplyr::summarise(
      do_union = TRUE,
      .groups = "drop"
    )

  # Define Nova Scotia pilot extent
  boundary <- sf::st_as_sfc(
    sf::st_bbox(
      c(
        xmin = -67,
        ymin = 43,
        xmax = -59,
        ymax = 48
      ),
      crs = sf::st_crs(4326)
    )
  )

  # Clip to pilot area
  eco <- suppressWarnings(
    sf::st_intersection(eco, boundary)
  )

  # Repair again if clipping introduced invalid geometry
  eco <- sf::st_make_valid(eco)

  # Remove empty geometries
  eco <- eco[!sf::st_is_empty(eco), ]
  v <- terra::vect(eco)
  # exact=TRUE returns fractional cell overlap. Do not interpolate soil ranks.
  dat <- terra::extract(env, v, exact = TRUE, cells = FALSE)
  if (!'fraction' %in% names(dat)) {
    stop('terra::extract did not return coverage fractions')
  }
  dat$eco_code <- as.character(eco[[key]][dat$ID])
  variables <- c(
    'temperature_c',
    'precipitation_mm_year',
    'organic_carbon',
    'ph',
    'texture_rank'
  )
  # The raster already stores eligible_area_m2. Multiply by exact polygon overlap.
  dat$weight_m2 <- dat$eligible_area_m2 * dat$fraction
  dat <- dat[is.finite(dat$weight_m2) & dat$weight_m2 > 0, , drop = FALSE]
  if (!nrow(dat)) {
    stop('No valid eligible soil cells within ecoregions')
  }
  # Separate variable-specific coverage, avoiding missing values bias.
  weighted_stats <- function(x, w) {
    ok <- is.finite(x) & is.finite(w) & w > 0
    if (!any(ok)) {
      return(c(mean = NA_real_, sd = NA_real_, area_m2 = 0))
    }
    x <- x[ok]
    w <- w[ok]
    mu <- stats::weighted.mean(x, w)
    # Population weighted SD: matches area-weighted distribution of cells.
    sd <- sqrt(sum(w * (x - mu)^2) / sum(w))
    c(mean = mu, sd = sd, area_m2 = sum(w))
  }
  groups <- split(dat, dat$eco_code)
  rows <- lapply(names(groups), function(code) {
    g <- groups[[code]]
    res <- list(eco_code = code, eligible_area_m2 = sum(g$weight_m2))
    for (variable in variables) {
      s <- weighted_stats(g[[variable]], g$weight_m2)
      res[[paste0(variable, '_mean')]] <- unname(s['mean'])
      res[[paste0(variable, '_sd')]] <- unname(s['sd'])
      res[[paste0(variable, '_valid_area_m2')]] <- unname(s['area_m2'])
    }
    as.data.frame(res)
  })
  result <- do.call(rbind, rows)
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(result, output, row.names = FALSE)
  output
}

# Optional targets to append to your EXISTING _targets.R list.
# Requires a soil_properties target (see setup instructions).
spade_ns_targets <- function() {
  list(
    targets::tar_target(
      ns_soil_file,
      spade_ns_soil(hwsd_schema$raster$file[1], soil_properties),
      format = 'file'
    ),
    targets::tar_target(
      ns_environment_file,
      spade_ns_integrate(ns_soil_file, era5_climatology_file),
      format = 'file'
    ),
    targets::tar_target(
      ns_ecoregion_stats_file,
      spade_ns_ecoregion_stats(ns_environment_file, ecoregions),
      format = 'file'
    )
  )
}
