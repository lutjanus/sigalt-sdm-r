# Raster helpers (terra). Same conventions as the Python version: cells are numbered
# row by row from the top-left corner; areas use a spherical Earth (R = 6371.0088 km).

#' Read single-band rasters into one SpatRaster (layer names = file names without extension)
#' @param x a folder or a vector of file paths
#' @export
read_stack <- function(x) {
  files <- if (length(x) == 1 && dir.exists(x)) {
    list.files(x, pattern = "\\.(tif|tiff|asc|img|nc|vrt)$", full.names = TRUE, ignore.case = TRUE)
  } else x
  if (!length(files)) stop("No rasters found in ", x)
  r <- terra::rast(files)  # fails if the grids differ: resample first
  names(r) <- tools::file_path_sans_ext(basename(files))
  r
}

#' Area of every cell in km2 (latitude-corrected for geographic grids)
#' @export
cell_area_km2 <- function(r) {
  h <- terra::nrow(r); w <- terra::ncol(r)
  dx <- terra::xres(r); dy <- terra::yres(r)
  if (!terra::is.lonlat(r, warn = FALSE) && !is.na(terra::crs(r)) && terra::crs(r) != "") {
    return(matrix(dx * dy / 1e6, h, w))
  }
  lat <- terra::yFromRow(r, 1:h)
  R <- 6371.0088
  a <- R^2 * (dx * pi / 180) * abs(sin((lat + dy / 2) * pi / 180) - sin((lat - dy / 2) * pi / 180))
  matrix(rep(a, times = w), h, w)
}

#' Values of valid cells as a data.frame plus their cell numbers (1-based, row-major)
#' @export
stack_to_table <- function(stack, mask = NULL) {
  v <- terra::values(stack, mat = TRUE)
  ok <- stats::complete.cases(v)
  if (!is.null(mask)) ok <- ok & as.vector(mask)
  idx <- which(ok)
  list(table = as.data.frame(v[idx, , drop = FALSE]), cells = idx)
}

#' Matrix (rows x cols) from values at given cells
#' @export
table_to_matrix <- function(values, cells, template, fill = NA_real_) {
  out <- rep(fill, terra::ncell(template))
  out[cells] <- values
  matrix(out, terra::nrow(template), terra::ncol(template), byrow = TRUE)
}

#' Write a matrix as a raster on the grid of `template`
#' @export
write_matrix <- function(m, template, path, datatype = "FLT4S") {
  r <- terra::rast(template, nlyrs = 1)
  terra::values(r) <- as.vector(t(m))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  terra::writeRaster(r, path, overwrite = TRUE, datatype = datatype, NAflag = -9999)
  invisible(path)
}

#' Layer as a numeric matrix (rows x cols)
#' @export
as_matrix <- function(r) terra::as.matrix(r, wide = TRUE)

#' Values of every layer at points
#' @export
sample_stack <- function(stack, x, y) {
  e <- terra::extract(stack, cbind(x, y))
  as.data.frame(e[, names(stack), drop = FALSE])
}

#' Logical vector (one per cell) of cells whose centre falls inside polygons
#' @export
mask_from_vector <- function(vector_path, template) {
  v <- terra::vect(vector_path)
  if (!terra::same.crs(v, template)) v <- terra::project(v, template)
  m <- terra::rasterize(v, terra::rast(template, nlyrs = 1), field = 1, background = 0, touches = FALSE)
  as.vector(terra::values(m)) == 1
}

#' Row and column (1-based) of coordinates
#' @export
rowcol <- function(template, x, y) {
  cbind(row = terra::rowFromY(template, y), col = terra::colFromX(template, x))
}

#' Gaussian filter identical to scipy.ndimage.gaussian_filter (mode "reflect", truncate 4)
#' @export
gaussian_filter <- function(m, sigma, truncate = 4) {
  if (sigma <= 0) return(m)
  rad <- as.integer(truncate * sigma + 0.5)
  k <- exp(-0.5 * ((-rad:rad) / sigma)^2); k <- k / sum(k)
  reflect_idx <- function(n, rad) {
    i <- (1 - rad):(n + rad)
    period <- 2 * n
    j <- ((i - 1) %% period)
    ifelse(j < n, j + 1, period - j)
  }
  filt1 <- function(v) {
    n <- length(v); ext <- v[reflect_idx(n, rad)]
    out <- numeric(n)
    for (s in seq_along(k)) out <- out + k[s] * ext[s:(s + n - 1)]
    out
  }
  m <- t(apply(m, 1, filt1))
  apply(m, 2, filt1)
}
