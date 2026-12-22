# SPADE: modern-data similarity pilot (Nova Scotia)
# Dependencies: terra, sf, dplyr, targets
# Source in _targets.R: source("R/SPADE_similarity_pilot.R")
# Append spade_similarity_targets() to your existing target list.

spade_similarity_pilot <- function(environment_file, ecoregions, stats_file,
                                   output = "data/processed/pilot/ns_similarity.csv",
                                   weights = c(TEMP = 20, PREC = 20, OC = 20,
                                               PH = 20, TX = 20)) {
  variables <- c(TEMP = "temperature_c", PREC = "precipitation_mm_year",
                 OC = "organic_carbon", PH = "ph", TX = "texture_rank")
  if (!identical(sort(names(weights)), sort(names(variables))) ||
      any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0) {
    stop("Supply five nonnegative named weights with a positive total")
  }
  weights <- weights[names(variables)] / sum(weights) # Modern normalized weights
  stats <- utils::read.csv(stats_file, stringsAsFactors = FALSE)
  if (anyDuplicated(stats$eco_code)) stop("Duplicate ecoregion IDs in statistics")
  eco <- sf::st_as_sf(ecoregions)
  id <- intersect(c("eco_code", "ECO_CODE", "ECO_ID", "Eco_Code"), names(eco))
  if (!length(id)) stop("No ecoregion identifier")
  id <- id[1]
  eco <- eco[!is.na(eco[[id]]), , drop = FALSE]
  eco <- sf::st_make_valid(sf::st_transform(eco, 4326))
  # Dissolve duplicate identifiers using sf's own geometry handling.
  eco <- dplyr::summarise(dplyr::group_by(eco, .data[[id]]),
                          do_union = TRUE, .groups = "drop")
  bounds <- sf::st_as_sfc(sf::st_bbox(c(xmin = -67, ymin = 43,
                                         xmax = -59, ymax = 48),
                                       crs = sf::st_crs(4326)))
  eco <- suppressWarnings(sf::st_intersection(eco, bounds))
  eco <- sf::st_make_valid(eco)
  eco <- eco[!sf::st_is_empty(eco), , drop = FALSE]
  eco <- eco[as.character(eco[[id]]) %in% stats$eco_code, , drop = FALSE]
  if (!nrow(eco)) stop("No pilot ecoregions intersect the raster")

  env <- terra::rast(environment_file)
  required <- c(unname(variables), "eligible_area_m2")
  if (!all(required %in% names(env))) stop("Missing environment layers")
  # Extract ONCE, using the same exact cell-overlap convention as pilot stats.
  dat <- terra::extract(env[[required]], terra::vect(eco), exact = TRUE)
  if (!"fraction" %in% names(dat)) stop("Missing exact cell overlap fraction")
  dat$eco_code <- as.character(eco[[id]][dat$ID])
  dat$area <- dat$eligible_area_m2 * dat$fraction
  dat <- dat[is.finite(dat$area) & dat$area > 0, , drop = FALSE]
  if (!nrow(dat)) stop("No eligible pixels extracted")

  codes <- intersect(stats$eco_code, unique(dat$eco_code))
  rows <- vector("list", length(codes) * length(codes))
  n <- 0L
  for (root in codes) {
    root_stats <- stats[stats$eco_code == root, , drop = FALSE]
    for (comparison in codes) {
      x <- dat[dat$eco_code == comparison, , drop = FALSE]
      component <- setNames(rep(NA_real_, length(variables)), names(variables))
      for (k in names(variables)) {
        v <- variables[[k]]
        mu <- root_stats[[paste0(v, "_mean")]]
        sd <- root_stats[[paste0(v, "_sd")]]
        valid <- is.finite(x[[v]]) & is.finite(x$area) & x$area > 0
        # Zero SD has no defined standardized difference. Report NA, not 1.
        if (!is.finite(mu) || !is.finite(sd) || sd <= 0 || !any(valid)) next
        d <- abs(x[[v]][valid] - mu) / sd
        dbar <- sum(x$area[valid] * d) / sum(x$area[valid])
        component[[k]] <- if (dbar == 0) 1 else min(1, 1 / dbar)
      }
      n <- n + 1L
      rows[[n]] <- data.frame(ROOTeCO = root, Eco_Code = comparison,
                             TEMP_SCORE = component[["TEMP"]],
                             PREC_SCORE = component[["PREC"]],
                             OC_SCORE = component[["OC"]],
                             PH_SCORE = component[["PH"]],
                             TX_SCORE = component[["TX"]],
                             SPADE_SCORE = if (all(is.finite(component)))
                               sum(component * weights) else NA_real_)
    }
  }
  result <- do.call(rbind, rows[seq_len(n)])
  if (anyDuplicated(result[c("ROOTeCO", "Eco_Code")])) stop("Duplicate similarity pairs")
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(result, output, row.names = FALSE)
  output
}

spade_similarity_targets <- function() {
  list(
    targets::tar_target(ns_similarity_file,
      spade_similarity_pilot(ns_environment_file, ecoregions,
                             ns_ecoregion_stats_file), format = "file")
  )
}
