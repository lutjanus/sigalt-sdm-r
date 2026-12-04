# End-to-end species distribution model from one YAML file (same options as Python).

#' Run the full SDM pipeline
#' @param cfg a list or the path of a YAML file (see inst/examples/sdm_config.yaml)
#' @export
run_sdm <- function(cfg) {
  if (is.character(cfg)) cfg <- yaml::yaml.load(paste(readLines(cfg, encoding = "UTF-8", warn = FALSE), collapse = "\n"))
  `%||%` <- function(a, b) if (is.null(a)) b else a
  out <- cfg$out %||% "outputs/sdm"; seed <- cfg$seed %||% 42
  dir.create(file.path(out, "maps"), recursive = TRUE, showWarnings = FALSE)
  present <- read_stack(cfg$environment$present)
  scenarios <- lapply(cfg$environment$scenarios %||% list(), read_stack)
  tmpl <- present[[1]]
  vals <- as.data.frame(terra::values(present))
  valid <- stats::complete.cases(vals)
  M <- if (!is.null(cfg$accessible_area)) mask_from_vector(cfg$accessible_area, tmpl) & valid else valid

  occ <- read_occurrences(cfg$occurrences)
  cells <- sort(unique(stats::na.omit(terra::cellFromXY(tmpl, cbind(occ$lon, occ$lat)))))
  cells <- cells[M[cells]]
  log <- list(records = nrow(occ), presence_cells_in_M = length(cells))

  b <- cfg$background %||% list(); n_bg <- b$n %||% 10000
  if (!is.null(b$target_group)) {
    tg <- read_occurrences(b$target_group)
    bg_cells <- target_group_background(tmpl, tg$lon, tg$lat, M, n_bg, b$sigma_cells %||% 2, seed)
    log$background <- sprintf("target-group (%d records)", nrow(tg))
  } else {
    bg_cells <- random_background(M, n_bg, seed); log$background <- "random"
  }
  log$background_cells <- length(bg_cells)
  P <- vals[cells, , drop = FALSE]; B <- vals[bg_cells, , drop = FALSE]
  xyp <- terra::xyFromCell(tmpl, cells); xyb <- terra::xyFromCell(tmpl, bg_cells)

  if (!is.null(cfg$variables)) {
    variables <- unlist(cfg$variables)
  } else {
    cf <- correlation_filter(B, cfg$correlation_threshold %||% 0.7, unlist(cfg$priority))
    variables <- cf$kept
    utils::write.csv(round(cf$cor, 3), file.path(out, "correlation_matrix.csv"))
  }
  log$variables <- variables
  cv <- cfg$cv %||% list()
  folds <- block_folds_joint(xyp[, 1], xyp[, 2], xyb[, 1], xyb[, 2], cv$block_size %||% 2, cv$k %||% 4, seed)
  thr_rule <- cfg$threshold %||% "p10"
  algos <- unlist(cfg$algorithms %||% c("rf", "brt"))
  models <- list(); cv_tabs <- list()
  for (a in intersect(algos, c("rf", "brt"))) {
    t <- cross_validate_ml(a, P, B, variables, folds$p, folds$b, thr_rule); t$algorithm <- a
    cv_tabs[[a]] <- t
    m <- .FITTERS[[a]](rbind(P[, variables, drop = FALSE], B[, variables, drop = FALSE]), c(rep(1, nrow(P)), rep(0, nrow(B))))
    models[[a]] <- list(kind = "ml", model = m)
    imp <- importance_ml(m); utils::write.csv(data.frame(variable = names(imp), importance = imp),
                                              file.path(out, paste0("importance_", a, ".csv")), row.names = FALSE)
  }
  if ("maxent" %in% algos) {
    mc <- cfg$maxent
    cal <- calibrate_maxent(mc$jar, P, B, variables, folds$p, folds$b, unlist(mc$features %||% c("l", "lq", "lqh")),
                            unlist(mc$rm %||% c(0.5, 1, 2, 3, 4)), thr_rule, file.path(out, "maxent_runs"), mc$memory %||% "2g")
    utils::write.csv(cal$table, file.path(out, "maxent_calibration.csv"), row.names = FALSE)
    lam <- read_lambdas(fit_swd(mc$jar, P, B, variables, file.path(out, "maxent_final"), cal$best$features, cal$best$rm))
    models$maxent <- list(kind = "mx", model = lam)
    log$maxent_selected <- list(features = cal$best$features, rm = cal$best$rm)
  }
  if (length(cv_tabs)) utils::write.csv(do.call(rbind, cv_tabs), file.path(out, "cross_validation.csv"), row.names = FALSE)

  predict_stack <- function(mod, stack) {
    tt <- stack_to_table(stack[[variables]])
    v <- if (mod$kind == "mx") predict_lambdas(mod$model, tt$table) else predict_ml(mod$model, tt$table)
    table_to_matrix(v, tt$cells, tmpl)
  }
  periods <- c(list(present = present), scenarios)
  maps <- list(); thr <- list()
  for (a in names(models)) {
    for (p in names(periods)) {
      maps[[paste(a, p)]] <- predict_stack(models[[a]], periods[[p]])
      write_matrix(maps[[paste(a, p)]], tmpl, file.path(out, "maps", sprintf("%s_%s.tif", a, p)))
    }
    mp <- as.vector(t(maps[[paste(a, "present")]]))
    thr[[a]] <- threshold(mp[cells], thr_rule, mp[bg_cells])
  }
  ref <- rbind(P[, variables, drop = FALSE], B[, variables, drop = FALSE])
  rows <- list()
  for (p in names(scenarios)) {
    tt <- stack_to_table(scenarios[[p]][[variables]])
    ex <- exdet(ref, tt$table)
    code <- c(analog = 0, univariate = 1, combinatorial = 2)[ex$class]
    write_matrix(table_to_matrix(code, tt$cells, tmpl), tmpl, file.path(out, "maps", paste0("exdet_", p, ".tif")))
    share <- prop.table(table(ex$class))
    for (a in names(models)) {
      r <- compare_maps(maps[[paste(a, "present")]], maps[[paste(a, p)]], thr[[a]], tmpl)
      rows[[length(rows) + 1]] <- data.frame(algorithm = a, scenario = p, threshold = thr[[a]], as.data.frame(r),
                                             t(stats::setNames(as.numeric(share), paste0("novel_", names(share)))))
    }
  }
  if (length(rows)) {
    all_cols <- unique(unlist(lapply(rows, names)))
    rows <- lapply(rows, function(r) { r[setdiff(all_cols, names(r))] <- NA; r[all_cols] })
    utils::write.csv(do.call(rbind, rows), file.path(out, "change_indicators.csv"), row.names = FALSE)
  }
  for (p in names(periods)) {
    bins <- lapply(names(models), function(a) (maps[[paste(a, p)]] >= thr[[a]]) * 1)
    if (length(bins)) write_matrix(Reduce(`+`, bins), tmpl, file.path(out, "maps", paste0("agreement_", p, ".tif")))
  }
  if (!is.null(cfg$polygons)) {
    fr <- cell_fractions(cfg$polygons, tmpl, cfg$polygon_field)
    z <- do.call(rbind, lapply(names(maps), function(k) zonal_indicators(maps[k], fr, cell_area_km2(tmpl),
                                                                         thr[[strsplit(k, " ")[[1]][1]]])))
    utils::write.csv(z, file.path(out, "zonal_indicators.csv"), row.names = FALSE)
  }
  log$thresholds <- thr
  writeLines(jsonlite::toJSON(log, auto_unbox = TRUE, pretty = TRUE), file.path(out, "run_log.json"))
  invisible(log)
}
