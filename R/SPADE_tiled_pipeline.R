# SPADE tiled full-domain pipeline, initial implementation
# Dependencies: targets, sf, terra, dplyr, arrow
# Assumes existing targets: continents, full_ecoregions, hwsd_schema,
# soil_properties, era5_climatology_file.
# Source in _targets.R and append spade_tile_targets() to the target list.

spade_make_tiles <- function(continents, ecoregions, degrees = 5) {
  stopifnot(degrees > 0, 360 %% degrees == 0, 180 %% degrees == 0)
  # Fixed longitude grid never creates a tile crossing +/-180.
  world <- sf::st_as_sfc(sf::st_bbox(
    c(xmin = -180, ymin = -90, xmax = 180, ymax = 90),
    crs = sf::st_crs(4326)
  ))
  grid <- sf::st_make_grid(world, cellsize = degrees, square = TRUE)
  tiles <- sf::st_sf(
    tile_id = sprintf('tile_%04d', seq_along(grid)),
    geometry = grid
  )
  eco <- sf::st_transform(sf::st_make_valid(sf::st_as_sf(ecoregions)), 4326)
  cont <- sf::st_transform(sf::st_make_valid(sf::st_as_sf(continents)), 4326)
  # Bounding-box prefilter is cheap; exact intersection avoids empty tiles.
  tiles <- sf::st_filter(tiles, cont, .predicate = sf::st_intersects)
  tiles <- sf::st_filter(tiles, eco, .predicate = sf::st_intersects)
  tiles <- tiles[order(tiles$tile_id), , drop = FALSE]
  if (!nrow(tiles)) {
    stop('No tiles overlap the study area')
  }
  widths <- vapply(
    sf::st_geometry(tiles),
    function(g) {
      bb <- sf::st_bbox(g)
      unname(bb['xmax'] - bb['xmin'])
    },
    numeric(1)
  )
  if (any(widths > degrees + 1e-6)) {
    stop('Oversized tile')
  }
  tiles
}

spade_process_tile <- function(
  tile_id,
  tiles,
  ecoregions,
  hwsd_file,
  soil_properties,
  climate_files,
  output_dir = 'data/processed/full/tiles'
) {
  tile <- tiles[tiles$tile_id == tile_id, , drop = FALSE]
  if (nrow(tile) != 1L) {
    stop('Missing or duplicate tile ', tile_id)
  }
  eco <- sf::st_transform(sf::st_make_valid(sf::st_as_sf(ecoregions)), 4326)
  if (!'eco_code' %in% names(eco)) {
    stop('Ecoregions need eco_code')
  }
  # Intersect only the polygons touching this tile, not all 208.
  # Clip using planar geometry so tile boundaries follow
  # constant longitude and latitude.
  old_s2 <- sf::sf_use_s2()

  on.exit(
    sf::sf_use_s2(old_s2),
    add = TRUE
  )

  sf::sf_use_s2(FALSE)

  eco <- suppressWarnings(
    sf::st_filter(eco, tile)
  )

  eco <- suppressWarnings(
    sf::st_intersection(
      sf::st_make_valid(eco),
      sf::st_make_valid(tile)
    )
  )

  eco <- sf::st_make_valid(eco)
  eco <- eco[!sf::st_is_empty(eco), c('eco_code'), drop = FALSE]
  if (!nrow(eco)) {
    stop('Empty tile after exact clipping: ', tile_id)
  }
  if (anyDuplicated(eco$eco_code)) {
    eco <- dplyr::summarise(
      dplyr::group_by(eco, eco_code),
      do_union = TRUE,
      .groups = 'drop'
    )
  }
  # Crop HWSD to the tile rectangle, never to an antimeridian-crossing ecoregion.
  ids <- terra::crop(terra::rast(hwsd_file), terra::vect(tile), snap = 'out')
  if (is.null(ids) || terra::ncell(ids) == 0) {
    stop('No HWSD cells for ', tile_id)
  }
  fields <- c('organic_carbon', 'ph', 'texture_rank', 'eligible_fraction')
  needed <- c('HWSD2_SMU_ID', fields)
  if (!all(needed %in% names(soil_properties))) {
    stop('Soil lookup fields missing')
  }
  if (anyDuplicated(soil_properties$HWSD2_SMU_ID)) {
    stop('Duplicate HWSD IDs')
  }
  # Four mapping-unit lookups; bounded to <=5x5 degrees per tile.
  soil <- Reduce(
    c,
    lapply(fields, function(field) {
      lut <- as.matrix(soil_properties[, c('HWSD2_SMU_ID', field)])
      terra::classify(ids, lut, others = NA)
    })
  )
  names(soil) <- fields
  climate_file <- spade_select_tile_climate(
    tile,
    climate_files
  )

  climate <- terra::rast(climate_file)
  climate <- climate[[c('temperature_c', 'precipitation_mm_year')]]
  # Only continuous climate values are interpolated.
  climate <- terra::project(climate, ids, method = 'bilinear')
  area <- terra::cellSize(ids, unit = 'm')
  names(area) <- 'cell_area_m2'
  env <- c(soil, climate, area)
  extracted <- terra::extract(
    env,
    terra::vect(eco),
    weights = TRUE
  )

  if (!"weight" %in% names(extracted)) {
    stop("No cell overlap weights")
  }
  extracted$eco_code <- as.character(eco$eco_code[extracted$ID])
  extracted$area_m2 <- extracted$cell_area_m2 *
    extracted$eligible_fraction *
    extracted$weight
  extracted <- extracted[
    is.finite(extracted$area_m2) &
      extracted$area_m2 > 0,
    ,
    drop = FALSE
  ]
  columns <- c(
    'eco_code',
    'temperature_c',
    'precipitation_mm_year',
    'organic_carbon',
    'ph',
    'texture_rank',
    'area_m2'
  )
  extracted <- extracted[, columns, drop = FALSE]
  # An empty tile is valid if it has no eligible mineral soil.
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  out <- file.path(
    output_dir,
    paste0(tile_id, ".parquet")
  )

  # Write to a unique temporary file first
  tmp <- tempfile(
    pattern = paste0(tile_id, "_"),
    tmpdir = output_dir,
    fileext = ".parquet"
  )

  on.exit(
    if (file.exists(tmp)) unlink(tmp),
    add = TRUE
  )

  arrow::write_parquet(
    extracted,
    tmp,
    compression = "zstd"
  )

  # Verify the temporary file
  if (!file.exists(tmp) || file.size(tmp) == 0) {
    stop("Parquet writing failed for ", tile_id)
  }

  # Replace the final output
  if (file.exists(out)) {
    unlink(out)
  }

  if (!file.rename(tmp, out)) {
    stop("Could not finalize Parquet file for ", tile_id)
  }

  out
}

spade_tile_stats <- function(files) {
  # Read one tile at a time and aggregate sufficient statistics, not raw cells.
  vars <- c(
    'temperature_c',
    'precipitation_mm_year',
    'organic_carbon',
    'ph',
    'texture_rank'
  )
  parts <- lapply(files, function(f) {
    x <- as.data.frame(arrow::read_parquet(f))
    if (!nrow(x)) {
      return(NULL)
    }
    groups <- split(x, x$eco_code)
    do.call(
      rbind,
      lapply(names(groups), function(code) {
        g <- groups[[code]]
        z <- list(eco_code = code, eligible_area_m2 = sum(g$area_m2))
        for (v in vars) {
          good <- is.finite(g[[v]]) & is.finite(g$area_m2) & g$area_m2 > 0
          w <- g$area_m2[good]
          a <- g[[v]][good]
          z[[paste0(v, '_w')]] <- sum(w)
          z[[paste0(v, '_wx')]] <- sum(w * a)
          z[[paste0(v, '_wx2')]] <- sum(w * a * a)

          # Track observed minimum and maximum for each tile/ecoregion.
          z[[paste0(v, '_min')]] <- if (length(a)) min(a) else Inf
          z[[paste0(v, '_max')]] <- if (length(a)) max(a) else -Inf
        }
        as.data.frame(z)
      })
    )
  })
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) {
    stop('No eligible environmental observations')
  }
  parts <- dplyr::bind_rows(parts)

  min_cols <- paste0(vars, "_min")
  max_cols <- paste0(vars, "_max")

  sum_cols <- setdiff(
    names(parts),
    c("eco_code", min_cols, max_cols)
  )

  sums <- parts |>
    dplyr::group_by(eco_code) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(sum_cols),
        sum
      ),
      dplyr::across(
        dplyr::all_of(min_cols),
        min
      ),
      dplyr::across(
        dplyr::all_of(max_cols),
        max
      ),
      .groups = "drop"
    )
  for (v in vars) {
    w <- sums[[paste0(v, '_w')]]
    mu <- ifelse(w > 0, sums[[paste0(v, '_wx')]] / w, NA_real_)
    variance <- ifelse(
      w > 0,
      pmax(0, sums[[paste0(v, '_wx2')]] / w - mu^2),
      NA_real_
    )
    # Constant observations have exactly zero variance.
    constant <- sums[[paste0(v, "_min")]] == sums[[paste0(v, "_max")]]

    variance[constant & w > 0] <- 0

    sums[[paste0(v, '_mean')]] <- mu
    sums[[paste0(v, '_sd')]] <- sqrt(variance)
    sums[[paste0(v, '_valid_area_m2')]] <- w
  }
  sums[, c(
    'eco_code',
    'eligible_area_m2',
    unlist(lapply(vars, function(v) {
      paste0(v, c('_mean', '_sd', '_valid_area_m2'))
    }))
  )]
}

spade_select_tile_climate <- function(
  tile,
  climate_files
) {
  bb <- sf::st_bbox(tile)

  # Prefer a raster whose extent fully contains the tile.
  for (file in climate_files) {
    r <- terra::rast(file)
    e <- terra::ext(r)

    if (
      bb["xmin"] >= terra::xmin(e) &&
        bb["xmax"] <= terra::xmax(e) &&
        bb["ymin"] >= terra::ymin(e) &&
        bb["ymax"] <= terra::ymax(e)
    ) {
      return(file)
    }
  }

  stop(
    "No regional ERA5 raster fully covers tile ",
    tile$tile_id
  )
}

# Stage 1: run only tile_environment_file, inspect files, then run tile_stats.
# Keep the older full_cell_file branch OUT of the active target list.
spade_tile_targets <- function() {
  list(
    targets::tar_target(
      spade_tiles,
      spade_make_tiles(continents, full_ecoregions, degrees = 5)
    ),
    targets::tar_target(
      spade_tile_id,
      spade_tiles$tile_id,
      iteration = 'vector'
    ),
    tar_target(
      tile_environment_file,
      spade_process_tile(
        spade_tile_id,
        spade_tiles,
        full_ecoregions,
        hwsd_schema$raster$file[1],
        soil_properties,
        era5_regional_climatology_file
      ),
      pattern = map(spade_tile_id),
      format = "file"
    ),
    targets::tar_target(tile_stats, spade_tile_stats(tile_environment_file))
  )
}
