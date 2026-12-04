# Random Forest and Boosted Regression Trees for presence-background data, with the same
# balancing as the Python version: balanced classes per tree for RF, and presences and
# background with equal total weight for BRT (Elith et al. 2008; Valavi et al. 2021).

.bg_weights <- function(y) {
  w <- ifelse(y == 1, 0.5 / max(sum(y == 1), 1), 0.5 / max(sum(y == 0), 1))
  w * length(y)
}

#' Random Forest with class-balanced bootstrap samples (down-sampling, Valavi et al. 2021)
#' @export
fit_rf <- function(X, y, n_trees = 1000, min_leaf = 2, seed = 42) {
  set.seed(seed)
  yf <- factor(y, levels = c(0, 1))
  np <- sum(y == 1)
  randomForest::randomForest(x = as.data.frame(X), y = yf, ntree = n_trees, nodesize = min_leaf,
                             strata = yf, sampsize = c(np, np), replace = TRUE)
}

#' BRT (gbm) with early stopping on a 10 % hold-out, as in the Python version
#' @export
fit_brt <- function(X, y, learning_rate = 0.005, max_depth = 3, subsample = 0.75, max_trees = 5000, seed = 42) {
  set.seed(seed)
  d <- data.frame(y = y, X, check.names = FALSE)
  o <- sample(nrow(d)); d <- d[o, ]; w <- .bg_weights(d$y)
  m <- gbm::gbm(y ~ ., data = d, weights = w, distribution = "bernoulli", n.trees = max_trees,
                interaction.depth = max_depth, shrinkage = learning_rate, bag.fraction = subsample,
                train.fraction = 0.9, verbose = FALSE)
  m$best_trees <- suppressWarnings(gbm::gbm.perf(m, method = "test", plot.it = FALSE))
  m
}

.FITTERS <- list(rf = fit_rf, brt = fit_brt)

#' Relative suitability (0-1) from a fitted RF or BRT
#' @export
predict_ml <- function(model, X) {
  X <- as.data.frame(X)
  if (inherits(model, "randomForest")) return(stats::predict(model, X, type = "prob")[, "1"])
  stats::predict(model, X, n.trees = model$best_trees, type = "response")
}

#' Spatial-block cross-validation of "rf" or "brt"
#' @export
cross_validate_ml <- function(algo, pres, bg, variables, fold_p, fold_b, thr_rule = "p10", ...) {
  rows <- lapply(sort(unique(fold_p)), function(f) {
    X <- rbind(pres[fold_p != f, variables, drop = FALSE], bg[fold_b != f, variables, drop = FALSE])
    y <- c(rep(1, sum(fold_p != f)), rep(0, sum(fold_b != f)))
    m <- .FITTERS[[algo]](X, y, ...)
    data.frame(fold = f, evaluate_model(predict_ml(m, pres[fold_p != f, variables, drop = FALSE]),
                                        predict_ml(m, pres[fold_p == f, variables, drop = FALSE]),
                                        predict_ml(m, bg[fold_b == f, variables, drop = FALSE]), thr_rule))
  })
  do.call(rbind, rows)
}

#' Variable importance (mean decrease Gini for RF, relative influence for BRT)
#' @export
importance_ml <- function(model) {
  if (inherits(model, "randomForest")) {
    v <- randomForest::importance(model)[, 1]
  } else {
    s <- summary(model, n.trees = model$best_trees, plotit = FALSE); v <- stats::setNames(s$rel.inf, s$var)
  }
  sort(v / sum(v), decreasing = TRUE)
}
