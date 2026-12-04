# Clean and thin occurrence records (GBIF, OBIS, field data). Same steps and order as the
# Python version, so the log of removed records can be reported in Methods.

.LON <- c("decimalLongitude", "decimallongitude", "longitude", "lon", "x", "long", "Longitude", "LONGITUDE")
.LAT <- c("decimalLatitude", "decimallatitude", "latitude", "lat", "y", "Latitude", "LATITUDE")
.col <- function(df, opts) { o <- opts[opts %in% names(df)]; if (length(o)) o[1] else NULL }

#' Read occurrences from CSV/TSV (GBIF/OBIS names recognised), GeoPackage or shapefile
#' @export
read_occurrences <- function(path, species = NULL) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("gpkg", "shp", "geojson", "kml")) {
    g <- sf::st_read(path, quiet = TRUE)
    if (!isTRUE(sf::st_is_longlat(g))) g <- sf::st_transform(g, 4326)
    xy <- sf::st_coordinates(g)
    df <- sf::st_drop_geometry(g)
    df$lon <- xy[, 1]; df$lat <- xy[, 2]
  } else {
    sep <- if (ext %in% c("tsv", "txt")) "\t" else ","
    df <- utils::read.csv(path, sep = sep, quote = "\"", stringsAsFactors = FALSE, check.names = FALSE)
    lo <- .col(df, .LON); la <- .col(df, .LAT)
    if (is.null(lo) || is.null(la)) stop(basename(path), ": longitude/latitude columns not found")
    names(df)[names(df) == lo] <- "lon"; names(df)[names(df) == la] <- "lat"
  }
  df$source <- basename(path)
  if (!is.null(species)) {
    sc <- .col(df, c("scientificName", "species", "scientificname", "acceptedScientificName"))
    if (!is.null(sc)) df <- df[grepl(species, df[[sc]], ignore.case = TRUE), ]
  }
  df
}

#' Filter, deduplicate and thin occurrences. Returns list(data, log)
#' @param thin "cell" (one per cell of `template`) or e.g. "10km"
#' @export
clean_occurrences <- function(df, max_uncertainty = NULL, years = NULL, exclude_basis = NULL, within = NULL,
                              template = NULL, thin = NULL, seed = 42) {
  log <- data.frame(step = "input", records = nrow(df))
  add <- function(step) log <<- rbind(log, data.frame(step = step, records = nrow(df)))
  df$lon <- suppressWarnings(as.numeric(df$lon)); df$lat <- suppressWarnings(as.numeric(df$lat))
  df <- df[!is.na(df$lon) & !is.na(df$lat) & df$lon >= -180 & df$lon <= 180 & df$lat >= -90 & df$lat <= 90 &
             !(df$lon == 0 & df$lat == 0), ]
  add("valid coordinates")
  if (!is.null(max_uncertainty)) {
    c <- .col(df, c("coordinateUncertaintyInMeters", "coordinateuncertaintyinmeters"))
    if (!is.null(c)) {
      u <- suppressWarnings(as.numeric(df[[c]]))
      df <- df[is.na(u) | u <= max_uncertainty, ]
      add(sprintf("uncertainty <= %s m (missing kept)", max_uncertainty))
    }
  }
  if (!is.null(years)) {
    y <- if ("year" %in% names(df)) suppressWarnings(as.numeric(df$year)) else NULL
    ed <- .col(df, c("eventDate", "eventdate"))
    if (is.null(y) && !is.null(ed)) y <- as.numeric(substr(df[[ed]], 1, 4))
    if (!is.null(y)) {
      df <- df[!is.na(y) & y >= years[1] & y <= years[2], ]
      add(sprintf("years %s-%s", years[1], years[2]))
    }
  }
  if (!is.null(exclude_basis)) {
    c <- .col(df, c("basisOfRecord", "basisofrecord"))
    if (!is.null(c)) {
      df <- df[!toupper(as.character(df[[c]])) %in% toupper(exclude_basis), ]
      add(paste0("basisOfRecord excluded: ", paste(exclude_basis, collapse = ",")))
    }
  }
  df <- df[!duplicated(df[, c("lon", "lat")]), ]
  add("unique coordinates")
  if (!is.null(within)) {
    poly <- sf::st_union(sf::st_transform(sf::st_read(within, quiet = TRUE), 4326))
    pts <- sf::st_as_sf(df, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
    df <- df[lengths(sf::st_within(pts, poly)) > 0, ]
    add(paste("inside", basename(within)))
  }
  cell <- NULL
  if (!is.null(template)) {
    r <- terra::rast(template)
    cell <- terra::cellFromXY(r, cbind(df$lon, df$lat))
    v <- terra::values(r)[, 1]
    ok <- !is.na(cell) & !is.na(v[ifelse(is.na(cell), 1, cell)])
    df <- df[ok, ]; cell <- cell[ok]
    add(paste("on valid cells of", basename(template)))
  }
  if (!is.null(thin)) {
    set.seed(seed)
    if (thin == "cell") {
      if (is.null(cell)) stop("thin = 'cell' needs a template")
      o <- sample(nrow(df)); df <- df[o, ]; cell <- cell[o]
      df <- df[!duplicated(cell), ]
    } else {
      df <- thin_by_distance(df, as.numeric(sub("km", "", tolower(thin))), seed)
    }
    add(paste0("thinning (", thin, ")"))
  }
  rownames(df) <- NULL
  list(data = df, log = log)
}

#' Random greedy thinning: keep points at least `km` apart (haversine)
#' @export
thin_by_distance <- function(df, km, seed = 42) {
  set.seed(seed)
  o <- sample(nrow(df))
  lon <- df$lon[o] * pi / 180; lat <- df$lat[o] * pi / 180
  kept <- integer(0)
  for (i in seq_along(o)) {
    if (length(kept)) {
      d <- 2 * 6371.0088 * asin(sqrt(sin((lat[kept] - lat[i]) / 2)^2 +
                                       cos(lat[i]) * cos(lat[kept]) * sin((lon[kept] - lon[i]) / 2)^2))
      if (any(d < km)) next
    }
    kept <- c(kept, i)
  }
  df[o[kept], ]
}
