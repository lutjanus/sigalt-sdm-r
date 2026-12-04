# Background points and predictor selection (same rules as the Python version).

#' Cells sampled uniformly from TRUE cells of a logical mask (one value per cell)
#' @export
random_background <- function(mask, n = 10000, seed = 42, exclude = NULL) {
  cells <- setdiff(which(mask), exclude)
  set.seed(seed)
  cells[sample.int(length(cells), min(n, length(cells)))]
}

#' Smoothed density of target-group records (sums to 1 over the mask)
#' @export
bias_surface <- function(template, x, y, mask, sigma_cells = 2) {
  h <- terra::nrow(template); w <- terra::ncol(template)
  rc <- rowcol(template, x, y)
  rc <- rc[stats::complete.cases(rc), , drop = FALSE]
  counts <- matrix(0, h, w)
  for (i in seq_len(nrow(rc))) counts[rc[i, 1], rc[i, 2]] <- counts[rc[i, 1], rc[i, 2]] + 1
  M <- matrix(mask, h, w, byrow = TRUE)
  s <- gaussian_filter(counts, sigma_cells) * M
  mx <- max(s[M])
  s <- if (mx > 0) s + M * mx * 1e-3 else M * 1
  s / sum(s)
}

#' Background sampled in proportion to the bias surface
#' @export
target_group_background <- function(template, x, y, mask, n = 10000, sigma_cells = 2, seed = 42) {
  p <- as.vector(t(bias_surface(template, x, y, mask, sigma_cells)))
  cells <- which(p > 0)
  set.seed(seed)
  cells[sample.int(length(cells), min(n, length(cells)), prob = p[cells])]
}

#' Drop one of each pair of predictors with |r| >= threshold, keeping `priority` first
#' @export
correlation_filter <- function(df, threshold = 0.7, priority = NULL, method = "pearson") {
  cols <- c(intersect(priority, names(df)), setdiff(names(df), priority))
  cm <- stats::cor(df[, cols], method = method, use = "pairwise.complete.obs")
  kept <- character(0)
  for (c in cols) if (all(abs(cm[c, kept]) < threshold)) kept <- c(kept, c)
  list(kept = kept, cor = cm)
}
