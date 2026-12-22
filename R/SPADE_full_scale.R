# SPADE full-scale modern similarity pipeline
# Dependencies: targets, sf, terra, dplyr, arrow
# Source from _targets.R, then append spade_full_targets() to existing targets.
# Reuses: ecoregions, hwsd_schema, soil_properties, era5_climatology_file.
# All outputs are derived from modern data, not ENASGIPS reference data.

spade_fields <- c(
  TEMP = 'temperature_c',
  PREC = 'precipitation_mm_year',
  OC = 'organic_carbon',
  PH = 'ph',
  TX = 'texture_rank'
)
spade_bbox <- c(xmin = -170, ymin = 20, xmax = 45, ymax = 75)

spade_prepare_ecoregions <- function(ecoregions, continents) {
  eco <- ecoregions |>
    sf::st_transform(4326) |>
    sf::st_make_valid()

  eco$eco_code <- as.character(eco$eco_code)

  eco <- eco |>
    dplyr::filter(
      grepl("^(NA|PA)[0-9]{4}$", eco_code)
    )

  study_area <- sf::st_union(continents)

  eco <- suppressWarnings(
    sf::st_intersection(eco, study_area)
  )

  eco |>
    dplyr::group_by(eco_code) |>
    dplyr::summarise(
      do_union = TRUE,
      .groups = "drop"
    )
}

spade_one_ecoregion <- function(code, ecoregions) {
  x <- ecoregions[ecoregions$eco_code == code, , drop = FALSE]
  if (nrow(x) != 1L) {
    stop('Expected one polygon for ', code)
  }
  x
}

spade_build_cells <- function(
  code,
  ecoregions,
  hwsd_file,
  soil_properties,
  climate_file,
  out_dir = 'data/processed/full/cells'
) {
  eco <- spade_one_ecoregion(code, ecoregions)
  if (!sf::st_is_valid(eco)) {
    stop('Invalid ecoregion ', code)
  }
  v <- terra::vect(eco)
  hwsd <- terra::rast(hwsd_file)
  # Crop before mapping IDs: avoids global raster reclassification.
  ids <- terra::crop(hwsd, v, snap = 'out')
  if (is.null(ids) || terra::ncell(ids) == 0L) {
    stop('No HWSD coverage: ', code)
  }
  lookup <- as.data.frame(soil_properties)
  needed <- c(
    'HWSD2_SMU_ID',
    'organic_carbon',
    'ph',
    'texture_rank',
    'eligible_fraction'
  )
  if (!all(needed %in% names(lookup))) {
    stop('Missing soil lookup columns')
  }
  if (anyDuplicated(lookup$HWSD2_SMU_ID)) {
    stop('Duplicate mapping unit IDs')
  }
  props <- needed[-1]
  # Substitute mapping unit values without interpolating categorical IDs.
  soil <- Reduce(
    c,
    lapply(props, function(k) {
      pairs <- as.matrix(lookup[, c('HWSD2_SMU_ID', k)])
      terra::classify(ids, pairs, others = NA)
    })
  )
  names(soil) <- props
  climate <- terra::rast(climate_file)
  climate <- climate[[c('temperature_c', 'precipitation_mm_year')]]
  # Interpolate continuous climate fields onto HWSD grid, not soil classes.
  climate <- terra::project(climate, ids, method = 'bilinear')
  area <- terra::cellSize(ids, unit = 'm')
  names(area) <- 'cell_area_m2'
  stack <- c(soil, climate, area)
  # terra::extract(exact=TRUE) supplies fractional cell coverage at boundaries.
  dat <- terra::extract(stack, v, exact = TRUE, cells = FALSE)
  if (!'fraction' %in% names(dat)) {
    stop('Missing exact coverage fractions')
  }
  dat$area_m2 <- dat$cell_area_m2 * dat$eligible_fraction * dat$fraction
  dat <- dat[is.finite(dat$area_m2) & dat$area_m2 > 0, , drop = FALSE]
  if (!nrow(dat)) {
    stop('No eligible soil area for ', code)
  }
  dat <- dat[, c(unname(spade_fields), 'area_m2'), drop = FALSE]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out_dir, paste0(code, '.parquet'))
  arrow::write_parquet(dat, path, compression = 'zstd')
  path
}

spade_cell_stats <- function(path) {
  x <- as.data.frame(arrow::read_parquet(path))
  w <- x$area_m2
  out <- list(
    eco_code = tools::file_path_sans_ext(basename(path)),
    eligible_area_m2 = sum(w)
  )
  for (v in unname(spade_fields)) {
    ok <- is.finite(x[[v]]) & is.finite(w) & w > 0
    if (!any(ok)) {
      mu <- sd <- NA_real_
      coverage <- 0
    } else {
      a <- x[[v]][ok]
      ww <- w[ok]
      mu <- sum(a * ww) / sum(ww)
      sd <- sqrt(sum(ww * (a - mu)^2) / sum(ww))
      coverage <- sum(ww)
    }
    out[[paste0(v, '_mean')]] <- mu
    out[[paste0(v, '_sd')]] <- sd
    out[[paste0(v, '_valid_area_m2')]] <- coverage
  }
  as.data.frame(out)
}

spade_pairwise_root <- function(
  root_code,
  stats,
  cell_files,
  out_dir = 'data/processed/full/components'
) {
  root <- stats[stats$eco_code == root_code, , drop = FALSE]
  if (nrow(root) != 1L) {
    stop('Missing root statistics for ', root_code)
  }
  # Each root reads one comparison Parquet at a time.
  # O(N^2 * cells) compute; no N-by-cells object is held in memory.
  rows <- lapply(cell_files, function(path) {
    x <- as.data.frame(arrow::read_parquet(path))
    comparison <- tools::file_path_sans_ext(basename(path))
    component <- setNames(
      rep(NA_real_, length(spade_fields)),
      names(spade_fields)
    )
    for (k in names(spade_fields)) {
      v <- spade_fields[[k]]
      mu <- root[[paste0(v, '_mean')]]
      sd <- root[[paste0(v, '_sd')]]
      ok <- is.finite(x[[v]]) & is.finite(x$area_m2) & x$area_m2 > 0
      if (!is.finite(mu) || !is.finite(sd) || sd <= 0 || !any(ok)) {
        next
      }
      avg_z <- sum(x$area_m2[ok] * abs(x[[v]][ok] - mu)) /
        (sd * sum(x$area_m2[ok]))
      component[[k]] <- if (avg_z == 0) 1 else min(1, 1 / avg_z)
    }
    data.frame(
      ROOTeCO = root_code,
      Eco_Code = comparison,
      TEMP_SCORE = component['TEMP'],
      PREC_SCORE = component['PREC'],
      OC_SCORE = component['OC'],
      PH_SCORE = component['PH'],
      TX_SCORE = component['TX'],
      row.names = NULL
    )
  })
  result <- do.call(rbind, rows)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out_dir, paste0(root_code, '.csv'))
  utils::write.csv(result, path, row.names = FALSE)
  path
}

spade_collect_components <- function(
  files,
  output = 'data/processed/full/similarity_components.csv'
) {
  x <- do.call(rbind, lapply(files, utils::read.csv))
  if (anyDuplicated(x[c('ROOTeCO', 'Eco_Code')])) {
    stop('Duplicate similarity pairs')
  }
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, output, row.names = FALSE)
  output
}

spade_full_targets <- function() {
  list(
    targets::tar_target(
      full_eco_code,
      full_ecoregions$eco_code,
      iteration = 'vector'
    ),
    targets::tar_target(
      full_cell_file,
      spade_build_cells(
        full_eco_code,
        full_ecoregions,
        hwsd_schema$raster$file[1],
        soil_properties,
        era5_climatology_file
      ),
      pattern = map(full_eco_code),
      format = 'file'
    ),
    targets::tar_target(
      full_stats_one,
      spade_cell_stats(full_cell_file),
      pattern = map(full_cell_file)
    ),
    targets::tar_target(full_stats, dplyr::bind_rows(full_stats_one)),
    targets::tar_target(
      full_root_code,
      full_stats$eco_code,
      iteration = 'vector'
    ),
    targets::tar_target(
      full_component_file,
      spade_pairwise_root(full_root_code, full_stats, full_cell_file),
      pattern = map(full_root_code),
      format = 'file'
    ),
    targets::tar_target(
      full_similarity_file,
      spade_collect_components(full_component_file),
      format = 'file'
    )
  )
}
