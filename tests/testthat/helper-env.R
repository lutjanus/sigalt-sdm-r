# Synthetic predictors on a 0.1 degree grid (-100..-90 E, 10..20 N) and a virtual species.
make_env <- function() {
  root <- file.path(tempdir(), paste0("env_", sample.int(1e6, 1)))
  h <- 100; w <- 100
  set.seed(1)
  yy <- matrix(rep(0:(h - 1), w), h); xx <- matrix(rep(0:(w - 1), each = h), h)
  temp <- 20 + 10 * yy / h + matrix(rnorm(h * w, 0, 0.3), h)
  chl <- exp(-((xx - 30)^2) / 800) * 3 + matrix(rnorm(h * w, 0, 0.05), h)
  noise <- matrix(rnorm(h * w), h)
  land <- xx > 90
  temp[land] <- NA; chl[land] <- NA; noise[land] <- NA
  tmpl <- terra::rast(nrows = h, ncols = w, xmin = -100, xmax = -90, ymin = 10, ymax = 20, crs = "EPSG:4326")
  for (per in c("present", "future")) {
    dt <- if (per == "future") 3 else 0
    write_matrix(temp + dt, tmpl, file.path(root, per, "temp.tif"))
    write_matrix(chl, tmpl, file.path(root, per, "chl.tif"))
    write_matrix(noise, tmpl, file.path(root, per, "noise.tif"))
  }
  suit <- exp(-((temp - 25)^2) / 8) * pmax(chl / max(chl, na.rm = TRUE), 0)
  p <- as.vector(t(ifelse(is.na(suit), 0, suit)))
  cells <- sample.int(h * w, 150, prob = p)
  r <- (cells - 1) %/% w; c <- (cells - 1) %% w
  occ <- data.frame(lon = -100 + (c + 0.5) * 0.1, lat = 20 - (r + 0.5) * 0.1,
                    year = sample(1990:2023, 150, TRUE),
                    basisOfRecord = sample(c("HUMAN_OBSERVATION", "FOSSIL_SPECIMEN"), 150, TRUE, c(.9, .1)))
  utils::write.csv(occ, file.path(root, "occ.csv"), row.names = FALSE)
  root
}
