env <- make_env()

test_that("occurrence cleaning and thinning", {
  df <- read_occurrences(file.path(env, "occ.csv"))
  res <- clean_occurrences(df, years = c(2000, 2023), exclude_basis = "FOSSIL_SPECIMEN",
                           template = file.path(env, "present/temp.tif"), thin = "cell")
  expect_lt(nrow(res$data), nrow(df))
  expect_true(all(diff(res$log$records) <= 0))
  th <- thin_by_distance(res$data, 30)
  lat <- th$lat * pi / 180; lon <- th$lon * pi / 180
  d <- 6371 * acos(pmin(outer(sin(lat), sin(lat)) + outer(cos(lat), cos(lat)) * cos(outer(lon, lon, "-")), 1))
  diag(d) <- Inf
  expect_gte(min(d), 30)
})

test_that("metrics", {
  set.seed(0)
  pres <- rnorm(200, 1); bg <- rnorm(5000)
  a <- auc(pres, bg)
  expect_gt(a, 0.7); expect_lt(a, 0.8)
  pr <- partial_roc(pres, bg, n_boot = 100)
  expect_gt(pr[["ratio"]], 1); expect_lt(pr[["p"]], 0.05)
  expect_gt(partial_roc(rnorm(200), bg, n_boot = 100)[["p"]], 0.05)
  expect_equal(threshold(1:100, "p10"), 10.9)
})

test_that("ExDet classes and MIC", {
  set.seed(0)
  ref <- as.data.frame(MASS::mvrnorm(2000, c(0, 0), matrix(c(1, .9, .9, 1), 2)))
  names(ref) <- c("a", "b")
  r <- exdet(ref, data.frame(a = c(0, 2, 10), b = c(0, -2, 0)))
  expect_equal(r$class, c("analog", "combinatorial", "univariate"))
  expect_equal(r$MIC[3], "a")
})

test_that("cell areas and change metrics", {
  tmpl <- read_stack(file.path(env, "present"))
  ca <- cell_area_km2(tmpl)
  expect_lt(ca[1, 1], ca[100, 1])
  expect_equal(sum(ca), 10 * 10 * 111.32^2 * cos(15 * pi / 180), tolerance = 0.02)
  a <- as_matrix(tmpl[["temp"]])
  r <- compare_maps(a, a, 25, tmpl)
  expect_equal(r$schoener_D, 1); expect_equal(r$jaccard, 1); expect_equal(r$gain_km2, 0)
})

test_that("gaussian_filter matches scipy reflect mode on a known case", {
  m <- matrix(0, 7, 7); m[4, 4] <- 1
  g <- gaussian_filter(m, 1)
  expect_equal(sum(g), 1, tolerance = 1e-12)
  expect_equal(g[4, 4], 0.15915589174187972, tolerance = 1e-10)  # scipy.ndimage value
  m <- matrix(0, 5, 6); m[1, 1] <- 1; m[5, 6] <- 2; m[3, 2] <- 3   # edges: reflect mode
  expect_equal(gaussian_filter(m, 1.5)[1, 1:3], c(0.36992788, 0.2861879, 0.16662299), tolerance = 1e-7)
})

test_that("predict from lambdas", {
  lam <- tempfile(fileext = ".lambdas")
  writeLines(c("temp, 2.0, 10.0, 30.0", "temp^2, -1.5, 100.0, 900.0", "'chl, 0.8, 1.0, 3.0", "`chl, 0.3, 0.0, 1.0",
               "(25.0<temp), 0.5, 0.0, 1.0", "temp*chl, 0.0, 0, 90", "linearPredictorNormalizer, 1.0",
               "densityNormalizer, 50.0", "numBackgroundPoints, 1000", "entropy, 6.0"), lam)
  L <- read_lambdas(lam)
  expect_equal(L$n_params, 5)
  X <- data.frame(temp = c(20, 28), chl = c(0.5, 2))
  lp <- 2 * (X$temp - 10) / 20 - 1.5 * (X$temp^2 - 100) / 800 + 0.8 * ifelse(X$chl <= 1, 0, (X$chl - 1) / 2) +
    0.3 * ifelse(X$chl >= 1, 0, 1 - X$chl) + 0.5 * (X$temp > 25)
  raw <- exp(lp - 1) / 50
  expect_equal(predict_lambdas(L, X, "raw"), raw)
  expect_equal(predict_lambdas(L, X), 1 - exp(-exp(6) * raw))
})

test_that("MaxEnt via maxent.jar reproduces Java output", {
  jar <- Sys.getenv("MAXENT_JAR")
  skip_if(jar == "" || !file.exists(jar) || Sys.which("java") == "", "set MAXENT_JAR to your maxent.jar")
  st <- read_stack(file.path(env, "present")); occ <- read.csv(file.path(env, "occ.csv"))
  P <- stats::na.omit(sample_stack(st, occ$lon, occ$lat))
  vals <- stats::na.omit(as.data.frame(terra::values(st))); set.seed(0); B <- vals[sample(nrow(vals), 2000), ]
  out <- file.path(tempdir(), "mx")
  L <- read_lambdas(fit_swd(jar, P, B, c("temp", "chl"), out, "lqh", 1, extra = "writebackgroundpredictions=true"))
  java <- read.csv(file.path(out, "species_backgroundPredictions.csv"))
  col <- grep("loglog", names(java), ignore.case = TRUE, value = TRUE)[1]
  expect_equal(predict_lambdas(L, B[seq_len(nrow(java)), c("temp", "chl")]), java[[col]], tolerance = 1e-4)
})

test_that("full pipeline", {
  out <- file.path(tempdir(), "sdm_out")
  cfg <- list(occurrences = file.path(env, "occ.csv"),
              environment = list(present = file.path(env, "present"), scenarios = list(future = file.path(env, "future"))),
              background = list(n = 2000), cv = list(block_size = 2.5, k = 4), algorithms = c("rf", "brt"), out = out)
  run_sdm(cfg)
  cv <- read.csv(file.path(out, "cross_validation.csv"))
  expect_true(all(tapply(cv$auc_test, cv$algorithm, mean) > 0.6))
  ch <- read.csv(file.path(out, "change_indicators.csv"))
  expect_setequal(ch$algorithm, c("rf", "brt"))
  expect_true(file.exists(file.path(out, "maps/agreement_future.tif")))
  expect_true(file.exists(file.path(out, "maps/exdet_future.tif")))
})
