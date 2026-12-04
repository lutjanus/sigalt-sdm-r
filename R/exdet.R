# ExDet: extrapolation detection for model transfers (Mesgaran et al. 2014).
# NT1 < 0: univariate novelty; NT1 = 0 and NT2 > 1: novel combination; else analog.

#' @export
exdet_nt1 <- function(ref, proj) {
  ref <- as.matrix(ref); proj <- as.matrix(proj)
  lo <- apply(ref, 2, min); hi <- apply(ref, 2, max)
  rng <- ifelse(hi > lo, hi - lo, 1)
  contrib <- sweep(pmin(pmin(sweep(proj, 2, lo), -sweep(proj, 2, hi)), 0), 2, rng, "/")
  list(nt1 = rowSums(contrib), contrib = contrib)
}

#' @export
exdet_nt2 <- function(ref, proj) {
  ref <- as.matrix(ref); proj <- as.matrix(proj)
  mu <- colMeans(ref)
  icov <- MASS::ginv(as.matrix(stats::cov(ref)))
  dref <- sqrt(rowSums((sweep(ref, 2, mu) %*% icov) * sweep(ref, 2, mu)))
  d <- sqrt(rowSums((sweep(proj, 2, mu) %*% icov) * sweep(proj, 2, mu)))
  d / max(dref)
}

.mic_nt2 <- function(ref, proj) {
  full <- exdet_nt2(ref, proj)
  best <- integer(nrow(proj)); gain <- rep(-Inf, nrow(proj))
  for (j in seq_len(ncol(ref))) {
    g <- full - exdet_nt2(ref[, -j, drop = FALSE], proj[, -j, drop = FALSE])
    upd <- g > gain; best[upd] <- j; gain[upd] <- g[upd]
  }
  best
}

#' NT1, NT2, novelty class and most influential covariate for each projection row
#' @export
exdet <- function(ref_df, proj_df) {
  cols <- names(ref_df)
  ref <- as.matrix(ref_df[, cols]); proj <- as.matrix(proj_df[, cols])
  a <- exdet_nt1(ref, proj); nt2 <- exdet_nt2(ref, proj)
  cls <- ifelse(a$nt1 < 0, "univariate", ifelse(nt2 > 1, "combinatorial", "analog"))
  mic <- rep("", nrow(proj))
  uni <- a$nt1 < 0
  if (any(uni)) mic[uni] <- cols[apply(a$contrib[uni, , drop = FALSE], 1, which.min)]
  comb <- cls == "combinatorial"
  if (any(comb)) mic[comb] <- cols[.mic_nt2(ref, proj[comb, , drop = FALSE])]
  data.frame(NT1 = a$nt1, NT2 = nt2, class = cls, MIC = mic)
}
