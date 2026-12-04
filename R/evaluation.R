# Spatial cross-validation and evaluation metrics for presence-background models.

#' Assign points to k folds by spatial blocks of side `block_size` (map units)
#' @export
block_folds <- function(x, y, block_size, k = 4, seed = 42) {
  key <- paste(floor(x / block_size), floor(y / block_size))
  blocks <- unique(key)
  set.seed(seed)
  fold_of <- stats::setNames((seq_along(blocks) - 1) %% k, sample(blocks))
  unname(fold_of[key])
}

#' Folds for presences and background from one shared block assignment
#' @export
block_folds_joint <- function(xp, yp, xb, yb, block_size, k = 4, seed = 42) {
  f <- block_folds(c(xp, xb), c(yp, yb), block_size, k, seed)
  list(p = f[seq_along(xp)], b = f[-seq_along(xp)])
}

#' ROC AUC of presence vs background scores (Mann-Whitney)
#' @export
auc <- function(pres, bg) {
  r <- rank(c(pres, bg))
  (sum(r[seq_along(pres)]) - length(pres) * (length(pres) + 1) / 2) / (length(pres) * length(bg))
}

#' Threshold from training presences: "mtp", "p10" (any "pN") or "maxsss" (needs bg)
#' @export
threshold <- function(train_pres, rule = "p10", bg = NULL) {
  p <- sort(train_pres)
  if (rule == "mtp") return(p[1])
  if (grepl("^p[0-9.]+$", rule)) return(unname(stats::quantile(p, as.numeric(sub("p", "", rule)) / 100, type = 7)))
  if (rule == "maxsss") {
    bg <- sort(bg)
    cand <- sort(unique(c(p, bg)))
    sens <- 1 - findInterval(cand, p, left.open = TRUE) / length(p)
    spec <- findInterval(cand, bg, left.open = TRUE) / length(bg)
    return(cand[which.max(sens + spec)])
  }
  stop("unknown rule ", rule)
}

#' @export
omission <- function(test_pres, thr) mean(test_pres < thr)

#' Partial ROC (Peterson et al. 2008): mean AUC ratio and p (share of ratios <= 1)
#' @export
partial_roc <- function(test_pres, bg, E = 0.05, n_boot = 500, frac = 0.5, seed = 42) {
  set.seed(seed)
  bg <- sort(bg)
  m <- max(1, round(length(test_pres) * frac))
  ratios <- numeric(0)
  for (b in seq_len(n_boot)) {
    s <- sort(sample(test_pres, m, replace = TRUE))
    th <- rev(sort(unique(c(s, bg))))
    sens <- 1 - findInterval(th, s, left.open = TRUE) / m
    area <- 1 - findInterval(th, bg, left.open = TRUE) / length(bg)
    keep <- sens >= 1 - E
    if (sum(keep) < 2) next
    a <- c(area[keep], 1); se <- c(sens[keep], 1)
    o <- order(a); a <- a[o]; se <- se[o]
    pa <- sum(diff(a) * (utils::head(se, -1) + utils::tail(se, -1)) / 2)
    null <- (1 - a[1]^2) / 2
    if (null > 0) ratios <- c(ratios, pa / null)
  }
  if (!length(ratios)) return(c(ratio = NA, p = NA))
  c(ratio = mean(ratios), p = mean(ratios <= 1))
}

#' Test AUC, omission at a training threshold and partial ROC
#' @export
evaluate_model <- function(train_pres, test_pres, test_bg, thr_rule = "p10", bg_all = NULL) {
  thr <- threshold(train_pres, thr_rule, bg_all)
  pr <- partial_roc(test_pres, test_bg)
  out <- list(auc_test = auc(test_pres, test_bg), omission = omission(test_pres, thr),
              proc_ratio = unname(pr["ratio"]), proc_p = unname(pr["p"]))
  names(out)[2] <- paste0("omission_", thr_rule)
  out
}
