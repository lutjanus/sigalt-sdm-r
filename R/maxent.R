# MaxEnt from R: SWD runs of maxent.jar, calibration and prediction from .lambdas files.
# maxent.jar (3.4.x) is downloaded by the user from the AMNH site; it is not redistributed.

.FEATURE_FLAGS <- c(l = "linear", q = "quadratic", p = "product", t = "threshold", h = "hinge")

#' Write a samples-with-data CSV (species, x, y, variables)
#' @export
write_swd <- function(df, path, species = "species") {
  out <- data.frame(species = species, x = if ("x" %in% names(df)) df$x else 0,
                    y = if ("y" %in% names(df)) df$y else 0, df[, setdiff(names(df), c("x", "y")), drop = FALSE],
                    check.names = FALSE)
  utils::write.csv(out, path, row.names = FALSE, quote = FALSE)
  path
}

#' Fit one MaxEnt model with maxent.jar; returns the path of species.lambdas
#' @export
fit_swd <- function(jar, presences, background, variables, out_dir, features = "lqh", rm = 1,
                    memory = "2g", extra = NULL, java = "java") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir <- normalizePath(out_dir)
  cols <- c(intersect(c("x", "y"), names(presences)), variables)
  s <- write_swd(presences[, cols, drop = FALSE], file.path(out_dir, "samples_swd.csv"))
  b <- write_swd(background[, intersect(cols, names(background)), drop = FALSE],
                 file.path(out_dir, "background_swd.csv"), "background")
  flags <- vapply(names(.FEATURE_FLAGS), function(k) paste0(.FEATURE_FLAGS[[k]], "=",
                  tolower(grepl(k, features, fixed = TRUE))), "")
  args <- c(paste0("-mx", memory), "-jar", jar, paste0("samplesfile=", s), paste0("environmentallayers=", b),
            paste0("outputdirectory=", out_dir), paste0("betamultiplier=", rm), "autofeature=false", flags,
            "outputformat=cloglog", "writebackgroundpredictions=false", "pictures=false", "plots=false",
            "responsecurves=false", "jackknife=false", "replicates=1", "addsamplestobackground=true",
            "warnings=false", "askoverwrite=false", "skipifexists=false", "autorun", "visible=false", extra)
  res <- system2(java, args, stdout = TRUE, stderr = TRUE)
  lam <- file.path(out_dir, "species.lambdas")
  if (!file.exists(lam)) stop("MaxEnt failed:\n", paste(utils::tail(res, 20), collapse = "\n"))
  lam
}

#' Read a .lambdas file
#' @export
read_lambdas <- function(path) {
  lines <- readLines(path)
  parts <- strsplit(lines, ",")
  meta <- list(); terms <- list()
  for (p in parts) {
    p <- trimws(p)
    if (length(p) == 2) meta[[p[1]]] <- as.numeric(p[2])
    if (length(p) == 4 && as.numeric(p[2]) != 0)
      terms[[length(terms) + 1]] <- list(name = p[1], lambda = as.numeric(p[2]), lo = as.numeric(p[3]), hi = as.numeric(p[4]))
  }
  structure(list(terms = terms, meta = meta, entropy = meta$entropy, n_params = length(terms)), class = "maxent_lambdas")
}

.feature <- function(name, lo, hi, X) {
  rng <- if (hi != lo) hi - lo else 1
  num <- "[-+0-9.eE]+"
  if (startsWith(name, "'")) { x <- X[[substring(name, 2)]]; return(ifelse(x <= lo, 0, (x - lo) / rng)) }
  if (startsWith(name, "`")) { x <- X[[substring(name, 2)]]; return(ifelse(x >= hi, 0, (hi - x) / rng)) }
  m <- regmatches(name, regexec(paste0("^\\((", num, ")<(.+)\\)$"), name))[[1]]
  if (length(m)) return(as.numeric(X[[m[3]]] > as.numeric(m[2])))
  m <- regmatches(name, regexec("^\\((.+)=(.+)\\)$", name))[[1]]
  if (length(m)) return(as.numeric(as.character(X[[m[2]]]) == m[3]))
  if (endsWith(name, "^2")) return((X[[sub("\\^2$", "", name)]]^2 - lo) / rng)
  if (grepl("*", name, fixed = TRUE)) { ab <- strsplit(name, "*", fixed = TRUE)[[1]]; return((X[[ab[1]]] * X[[ab[2]]] - lo) / rng) }
  (X[[name]] - lo) / rng
}

#' Predict raw, cloglog or logistic output from parsed lambdas
#' @export
predict_lambdas <- function(lam, X, output = "cloglog", clamp = TRUE) {
  X <- as.data.frame(X)
  if (clamp) for (t in lam$terms) if (grepl("^[A-Za-z_][A-Za-z0-9_.]*$", t$name) && t$name %in% names(X))
    X[[t$name]] <- pmin(pmax(X[[t$name]], t$lo), t$hi)
  lp <- numeric(nrow(X))
  for (t in lam$terms) lp <- lp + t$lambda * .feature(t$name, t$lo, t$hi, X)
  raw <- exp(lp - lam$meta$linearPredictorNormalizer) / lam$meta$densityNormalizer
  switch(output, raw = raw, cloglog = 1 - exp(-exp(lam$entropy) * raw),
         logistic = { c <- exp(lam$entropy); c * raw / (1 + c * raw) }, stop("unknown output"))
}

#' AICc (Warren & Seifert 2011) with raw output normalised over background + presences
#' @export
maxent_aicc <- function(lam, presences, background) {
  k <- lam$n_params; n <- nrow(presences)
  rp <- predict_lambdas(lam, presences, "raw"); rb <- predict_lambdas(lam, background, "raw")
  ll <- sum(log(rp / (sum(rb) + sum(rp))))
  if (n - k - 1 <= 0) return(Inf)
  2 * k - 2 * ll + 2 * k * (k + 1) / (n - k - 1)
}

#' Grid search over features x regularisation with spatial-block CV
#' (significant partial ROC, then lowest omission, then lowest AICc)
#' @export
calibrate_maxent <- function(jar, pres, bg, variables, fold_p, fold_b, feature_sets = c("l", "lq", "lqh"),
                             rms = c(0.5, 1, 2, 3, 4), thr_rule = "p10", workdir = tempfile("maxent_"), memory = "2g") {
  rows <- list()
  for (fs in feature_sets) for (rm in rms) {
    mets <- lapply(sort(unique(fold_p)), function(f) {
      lam <- read_lambdas(fit_swd(jar, pres[fold_p != f, ], bg[fold_b != f, ], variables,
                                  file.path(workdir, sprintf("%s_%s_f%s", fs, rm, f)), fs, rm, memory))
      as.data.frame(evaluate_model(predict_lambdas(lam, pres[fold_p != f, variables]),
                                   predict_lambdas(lam, pres[fold_p == f, variables]),
                                   predict_lambdas(lam, bg[fold_b == f, variables]), thr_rule))
    })
    mets <- do.call(rbind, mets)
    full <- read_lambdas(fit_swd(jar, pres, bg, variables, file.path(workdir, sprintf("%s_%s_full", fs, rm)), fs, rm, memory))
    r <- as.data.frame(as.list(colMeans(mets)))
    r$features <- fs; r$rm <- rm; r$n_params <- full$n_params
    r$aicc <- maxent_aicc(full, pres[, variables], bg[, variables])
    r$proc_significant_all_folds <- all(mets$proc_p < 0.05)
    rows[[length(rows) + 1]] <- r
  }
  tab <- do.call(rbind, rows)
  om <- paste0("omission_", thr_rule)
  cand <- if (any(tab$proc_significant_all_folds)) tab[tab$proc_significant_all_folds, ] else tab
  cand <- cand[cand[[om]] <= min(cand[[om]]) + 1e-9, ]
  list(table = tab, best = cand[order(cand$aicc), ][1, ], workdir = workdir)
}
