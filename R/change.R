# Compare suitability maps between scenarios with area-weighted indicators.

#' Suitable area, gain, loss, stable, net change and Jaccard of binary maps (matrices)
#' @export
binary_change <- function(a, b, thr, cell_km2) {
  ok <- is.finite(a) & is.finite(b)
  A <- a[ok] >= thr; B <- b[ok] >= thr; w <- cell_km2[ok]
  sa <- sum(w * A); sb <- sum(w * B); stable <- sum(w * (A & B)); union <- sum(w * (A | B))
  list(suitable_km2_a = sa, suitable_km2_b = sb, gain_km2 = sum(w * (!A & B)), loss_km2 = sum(w * (A & !B)),
       stable_km2 = stable, net_change_pct = if (sa > 0) 100 * (sb - sa) / sa else NA,
       jaccard = if (union > 0) stable / union else NA)
}

#' Schoener's D and Warren's I weighted by cell area
#' @export
overlap_D_I <- function(a, b, cell_km2) {
  ok <- is.finite(a) & is.finite(b)
  pa <- a[ok] * cell_km2[ok]; pb <- b[ok] * cell_km2[ok]
  pa <- pa / sum(pa); pb <- pb / sum(pb)
  list(schoener_D = 1 - 0.5 * sum(abs(pa - pb)), warren_I = 1 - 0.5 * sum((sqrt(pa) - sqrt(pb))^2))
}

#' All indicators for two maps on the grid of `template`
#' @export
compare_maps <- function(a, b, thr, template) {
  ca <- cell_area_km2(template)
  c(binary_change(a, b, thr, ca), overlap_D_I(a, b, ca))
}

#' Fraction (0-1) of each cell covered by each polygon (supersampling by `factor`)
#' @export
cell_fractions <- function(vector_path, template, field = NULL, factor = 5) {
  v <- terra::vect(vector_path)
  if (!terra::same.crs(v, template)) v <- terra::project(v, template)
  fine <- terra::disagg(terra::rast(template, nlyrs = 1), factor)
  nm <- if (is.null(field)) paste0("polygon_", seq_len(nrow(v)) - 1) else as.character(v[[field, drop = TRUE]])
  out <- list()
  for (n in unique(nm)) {
    r <- terra::rasterize(v[nm == n], fine, field = 1, background = 0)
    out[[n]] <- as_matrix(terra::aggregate(r, factor, mean))
  }
  out
}

#' Mean suitability and suitable area inside polygons
#' @export
zonal_indicators <- function(maps, fractions, cell_km2, thr = NULL) {
  rows <- list()
  for (z in names(fractions)) for (nm in names(maps)) {
    m <- maps[[nm]]; f <- fractions[[z]]
    ok <- is.finite(m) & f > 0
    w <- f[ok] * cell_km2[ok]
    r <- data.frame(zone = z, map = nm, area_km2 = sum(w),
                    mean_suitability = if (sum(w) > 0) stats::weighted.mean(m[ok], w) else NA)
    if (!is.null(thr)) r$suitable_km2 <- sum(w * (m[ok] >= thr))
    rows[[length(rows) + 1]] <- r
  }
  do.call(rbind, rows)
}
