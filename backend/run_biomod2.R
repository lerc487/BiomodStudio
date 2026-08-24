options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(jsonlite)
  library(terra)
  suppressWarnings(library(biomod2))
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript run_biomod2.R <job.json>")
config_path <- args[[1]]
if (!file.exists(config_path)) stop("Job configuration does not exist: ", config_path)
cfg <- jsonlite::fromJSON(config_path, simplifyVector = TRUE)
if (is.null(cfg$allow_tiny_sample)) cfg$allow_tiny_sample <- FALSE

dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(cfg$output_dir, "biomodstudio_run.log")
log_connection <- file(log_file, open = "wt", encoding = "UTF-8")
sink(log_connection, type = "output", split = TRUE)
sink(log_connection, type = "message", append = TRUE)
options(error = quote({
  cat("\n[BiomodStudio] 致命错误：", geterrmessage(), "\n", sep = "")
  flush.console()
}))
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_connection)
}, add = TRUE)

say <- function(...) {
  cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ..., "\n", sep = "")
  flush.console()
}

safe_name <- function(x) {
  x <- gsub("[^[:alnum:]_.-]+", "_", x)
  x <- gsub("_+", "_", x)
  ifelse(nchar(x) == 0, "species", x)
}

read_occurrences <- function(path) {
  data <- tryCatch(
    read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    error = function(e) read.csv(path, check.names = FALSE)
  )
  if (nrow(data) == 0) stop("物种数据表没有记录。")
  data
}

build_species_tables <- function(data, cfg) {
  resolve_column <- function(requested, aliases, label, required = TRUE) {
    if (nzchar(requested) && requested %in% names(data)) return(requested)
    normalized <- tolower(trimws(names(data)))
    alias_index <- match(tolower(aliases), normalized, nomatch = 0L)
    alias_index <- alias_index[alias_index > 0L]
    if (length(alias_index)) {
      detected <- names(data)[alias_index[[1]]]
      say("自动识别", label, "列：", detected)
      return(detected)
    }
    if (required) {
      stop("无法识别", label, "列。当前列名：", paste(names(data), collapse = ", "))
    }
    ""
  }

  lon_col <- resolve_column(cfg$lon_col,
                            c("lon", "long", "longitude", "x", "经度"), "经度")
  lat_col <- resolve_column(cfg$lat_col,
                            c("lat", "latitude", "y", "纬度"), "纬度")
  cfg$lon_col <- lon_col
  cfg$lat_col <- lat_col

  mode <- cfg$table_mode
  if (mode == "single") {
    response_col <- resolve_column(cfg$response_col,
                                   c("presence", "response", "occurrence", "pa", "出现", "是否出现"),
                                   "响应", required = cfg$observation_type == "presence_absence")
    response <- if (nzchar(response_col)) {
      data[[response_col]]
    } else rep(1, nrow(data))
    return(setNames(list(data.frame(
      lon = data[[cfg$lon_col]], lat = data[[cfg$lat_col]], response = response
    )), cfg$single_species))
  }
  if (mode == "long") {
    species_col <- resolve_column(cfg$species_col,
                                  c("species", "scientific_name", "taxon", "物种", "物种名"), "物种名称")
    response_col <- resolve_column(cfg$response_col,
                                   c("presence", "response", "occurrence", "pa", "出现", "是否出现"),
                                   "响应", required = cfg$observation_type == "presence_absence")
    species_names <- unique(as.character(data[[species_col]]))
    species_names <- species_names[!is.na(species_names) & nzchar(species_names)]
    out <- lapply(species_names, function(sp) {
      part <- data[as.character(data[[species_col]]) == sp, , drop = FALSE]
      response <- if (nzchar(response_col)) {
        part[[response_col]]
      } else rep(1, nrow(part))
      data.frame(lon = part[[cfg$lon_col]], lat = part[[cfg$lat_col]], response = response)
    })
    return(setNames(out, species_names))
  }
  if (mode == "wide") {
    excluded <- unique(c(cfg$lon_col, cfg$lat_col, cfg$species_col, cfg$response_col))
    species_cols <- setdiff(names(data), excluded)
    if (!length(species_cols)) stop("宽表中没有可用的物种0/1列。")
    out <- lapply(species_cols, function(sp) data.frame(
      lon = data[[cfg$lon_col]], lat = data[[cfg$lat_col]], response = data[[sp]]
    ))
    return(setNames(out, species_cols))
  }
  stop("未知表格结构：", mode)
}

load_environment <- function(cfg) {
  files <- list.files(cfg$environment_dir, pattern = "\\.(asc|tif|tiff|grd)$",
                      full.names = TRUE, ignore.case = TRUE)
  if (!length(files)) stop("环境目录中没有 ASC/TIF/TIFF/GRD 栅格。")
  file_names <- tools::file_path_sans_ext(basename(files))
  requested <- as.character(cfg$selected_variables)
  requested <- requested[nzchar(requested)]
  if (length(requested)) {
    missing <- setdiff(requested, file_names)
    if (length(missing)) stop("指定环境变量文件不存在：", paste(missing, collapse = ", "))
    files <- files[match(requested, file_names)]
    file_names <- requested
  }
  layers <- lapply(files, terra::rast)
  template <- layers[[1]]
  layers <- lapply(seq_along(layers), function(i) {
    layer <- layers[[i]]
    if (terra::nlyr(layer) != 1) stop("每个环境文件必须只有一个图层：", files[[i]])
    same <- terra::compareGeom(template, layer, stopOnError = FALSE)
    if (!same) {
      say("对齐环境变量：", basename(files[[i]]))
      layer <- terra::project(layer, template, method = "bilinear")
    }
    names(layer) <- file_names[[i]]
    layer
  })
  env <- do.call(c, layers)
  if (anyDuplicated(names(env))) names(env) <- make.unique(names(env))
  env
}

select_environment <- function(env, cfg) {
  requested <- as.character(cfg$selected_variables)
  requested <- requested[nzchar(requested)]
  if (length(requested)) {
    missing <- setdiff(requested, names(env))
    if (length(missing)) stop("指定环境变量不存在：", paste(missing, collapse = ", "))
    return(env[[requested]])
  }
  sample_values <- terra::spatSample(env, size = min(50000, terra::ncell(env)),
                                     method = "random", na.rm = TRUE, as.df = TRUE)
  numeric_ok <- vapply(sample_values, function(x) {
    is.numeric(x) && is.finite(stats::sd(x, na.rm = TRUE)) && stats::sd(x, na.rm = TRUE) > 0
  }, logical(1))
  sample_values <- sample_values[, numeric_ok, drop = FALSE]
  if (ncol(sample_values) < 2) return(env[[names(sample_values)]])

  correlation <- suppressWarnings(stats::cor(sample_values, method = "spearman", use = "pairwise.complete.obs"))
  keep <- colnames(correlation)
  threshold <- as.numeric(cfg$correlation_threshold)
  while (length(keep) > 1) {
    current <- abs(correlation[keep, keep, drop = FALSE])
    diag(current) <- 0
    max_cor <- max(current, na.rm = TRUE)
    if (!is.finite(max_cor) || max_cor <= threshold) break
    pair <- which(current == max_cor, arr.ind = TRUE)[1, ]
    v1 <- rownames(current)[pair[1]]
    v2 <- colnames(current)[pair[2]]
    mean1 <- mean(current[v1, setdiff(keep, v1)], na.rm = TRUE)
    mean2 <- mean(current[v2, setdiff(keep, v2)], na.rm = TRUE)
    keep <- setdiff(keep, if (mean1 >= mean2) v1 else v2)
  }
  max_vars <- max(1L, as.integer(cfg$max_variables))
  keep <- head(keep, max_vars)
  say("自动保留变量：", paste(keep, collapse = ", "))
  env[[keep]]
}

clean_species <- function(data, env) {
  data$lon <- suppressWarnings(as.numeric(data$lon))
  data$lat <- suppressWarnings(as.numeric(data$lat))
  data$response <- suppressWarnings(as.numeric(data$response))
  data <- data[is.finite(data$lon) & is.finite(data$lat) & is.finite(data$response), , drop = FALSE]
  data$response <- ifelse(data$response > 0, 1, 0)
  data <- unique(data[, c("lon", "lat", "response")])
  cells <- terra::cellFromXY(env[[1]], data[, c("lon", "lat")])
  values <- terra::extract(env, data[, c("lon", "lat")], ID = FALSE)
  keep <- !is.na(cells) & stats::complete.cases(values)
  data <- data[keep, , drop = FALSE]
  cells <- cells[keep]
  pres <- data$response == 1
  if (any(pres)) {
    keep_presence <- !duplicated(cells[pres])
    idx_presence <- which(pres)[keep_presence]
    idx_absence <- which(!pres)
    data <- data[c(idx_presence, idx_absence), , drop = FALSE]
  }
  data
}

sample_tier <- function(n_presence) {
  if (n_presence < 2) return("insufficient")
  if (n_presence == 2) return("two_point")
  if (n_presence < 5) return("tiny")
  if (n_presence < 10) return("exploratory")
  if (n_presence < 30) return("small")
  "standard"
}

policy_for <- function(n_presence, cfg) {
  tier <- sample_tier(n_presence)
  algorithms <- as.character(cfg$algorithms)
  if (tier == "two_point") {
    algorithms <- character()
  }
  if (tier == "tiny") {
    algorithms <- if (isTRUE(cfg$allow_tiny_sample)) c("MAXNET", "SRE") else character()
  }
  if (tier == "exploratory") algorithms <- intersect(algorithms, c("GLM", "SRE", "MAXNET"))
  if (tier == "small") algorithms <- intersect(algorithms, c("GLM", "GAM", "CTA", "RF", "SRE", "MAXNET"))
  if (!length(algorithms) && !(tier %in% c("insufficient", "two_point", "tiny"))) algorithms <- "GLM"

  cv <- as.character(cfg$cv_strategy)
  if (tier == "two_point") {
    cv <- "none"
  } else if (tier == "tiny") {
    cv <- "random"
  } else if (cv == "auto") {
    cv <- if (tier == "standard") "block" else if (tier == "small") "kfold" else "random"
  }
  list(
    tier = tier,
    algorithms = algorithms,
    cv = cv,
    two_point_mode = tier == "two_point" && isTRUE(cfg$allow_tiny_sample),
    tiny_mode = tier == "tiny" && isTRUE(cfg$allow_tiny_sample)
  )
}

write_point_map <- function(data, env, path, title) {
  grDevices::png(path, width = 1500, height = 1100, res = 160)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(env[[1]], main = title, xlab = "Longitude", ylab = "Latitude")
  points(data$lon[data$response == 1], data$lat[data$response == 1],
         pch = 21, bg = "cyan", col = "black", cex = 0.9)
}

write_suitability_map <- function(grid, points_data, path, title) {
  grDevices::png(path, width = 1500, height = 1100, res = 160)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(grid, col = hcl.colors(100, "YlOrRd"), main = title,
       xlab = "Longitude", ylab = "Latitude")
  points(points_data$lon[points_data$response == 1], points_data$lat[points_data$response == 1],
         pch = 21, bg = "cyan", col = "black", cex = 0.7)
}

build_two_point_similarity <- function(env, data) {
  presence_xy <- data[data$response == 1, c("lon", "lat"), drop = FALSE]
  if (nrow(presence_xy) != 2L) stop("两点环境相似性模式必须恰好有2个独立出现栅格点。")

  reference_values <- terra::extract(env, presence_xy, ID = FALSE)
  if (!all(stats::complete.cases(reference_values))) {
    stop("两个出现点中存在无法提取完整环境值的坐标。")
  }

  layer_stats <- terra::global(env, fun = c("mean", "sd"), na.rm = TRUE)
  means <- as.numeric(layer_stats[, "mean"])
  scales <- as.numeric(layer_stats[, "sd"])
  valid_scale <- is.finite(scales) & scales > 0
  if (!any(valid_scale)) stop("环境变量没有可用于相似性计算的变化。")

  env <- env[[which(valid_scale)]]
  reference_values <- reference_values[, valid_scale, drop = FALSE]
  means <- means[valid_scale]
  scales <- scales[valid_scale]

  distances <- lapply(seq_len(2L), function(point_index) {
    squared <- lapply(seq_len(terra::nlyr(env)), function(layer_index) {
      reference_z <- (reference_values[point_index, layer_index] - means[layer_index]) / scales[layer_index]
      layer_z <- (env[[layer_index]] - means[layer_index]) / scales[layer_index]
      (layer_z - reference_z)^2
    })
    squared_stack <- do.call(c, squared)
    if (terra::nlyr(squared_stack) == 1L) squared_stack[[1]] else terra::app(squared_stack, sum)
  })

  nearest_squared_distance <- terra::app(do.call(c, distances), min)
  similarity <- exp(-0.5 * nearest_squared_distance)
  similarity <- terra::clamp(similarity, lower = 0, upper = 1, values = TRUE)
  names(similarity) <- "two_point_environmental_similarity"
  list(grid = similarity, variables = names(env), reference_values = reference_values)
}

select_two_point_environment <- function(env, data, user_selected = FALSE) {
  if (terra::nlyr(env) <= 2L) return(env)
  if (isTRUE(user_selected)) return(env[[seq_len(2L)]])

  presence_xy <- data[data$response == 1, c("lon", "lat"), drop = FALSE]
  reference_values <- terra::extract(env, presence_xy, ID = FALSE)
  layer_sd <- as.numeric(terra::global(env, fun = "sd", na.rm = TRUE)[, 1])
  contrast <- abs(as.numeric(reference_values[1, ]) - as.numeric(reference_values[2, ])) / layer_sd
  contrast[!is.finite(contrast)] <- -Inf
  ranked <- order(contrast, decreasing = TRUE)
  ranked <- ranked[is.finite(contrast[ranked])]
  if (!length(ranked)) return(env[[seq_len(2L)]])
  env[[head(ranked, 2L)]]
}

run_species <- function(species_name, raw_data, env, cfg) {
  output <- file.path(cfg$output_dir, safe_name(species_name))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  data <- clean_species(raw_data, env)
  n_presence <- sum(data$response == 1)
  n_absence <- sum(data$response == 0)
  policy <- policy_for(n_presence, cfg)
  say("物种 ", species_name, "：出现点=", n_presence, "，缺失点=", n_absence,
      "，等级=", policy$tier)

  utils::write.csv(data, file.path(output, "clean_occurrences.csv"), row.names = FALSE)
  summary <- list(
    species = species_name,
    valid_presences = n_presence,
    valid_absences = n_absence,
    sample_tier = policy$tier,
    algorithms = policy$algorithms,
    cv_strategy = policy$cv,
    status = "prepared"
  )
  write_point_map(data, env, file.path(output, "occurrence_points.png"),
                  paste0(species_name, " occurrence points (n=", n_presence, ")"))

  if (policy$tier == "insufficient" ||
      (policy$tier == "two_point" && !policy$two_point_mode) ||
      (policy$tier == "tiny" && !policy$tiny_mode)) {
    summary$status <- "not_modelled_insufficient_presences"
    summary$exploratory_only <- FALSE
    jsonlite::write_json(summary, file.path(output, "summary.json"), pretty = TRUE, auto_unbox = TRUE)
    say("跳过正式建模：有效出现点少于5个；如有2-4个独立点且确需出图，可在界面主动启用极小样本探索性模式。")
    return(summary)
  }

  if (policy$two_point_mode) {
    say("警告：启用2点环境相似性探索模式；该结果不是物种分布模型预测。")
    requested_variables <- as.character(cfg$selected_variables)
    requested_variables <- requested_variables[nzchar(requested_variables)]
    species_env <- select_two_point_environment(
      env,
      data,
      user_selected = length(requested_variables) > 0L
    )
    say("2点环境相似性变量：", paste(names(species_env), collapse = ", "))
    result <- build_two_point_similarity(species_env, data)
    terra::writeRaster(
      result$grid,
      file.path(output, "two_point_environmental_similarity.tif"),
      overwrite = TRUE
    )
    write_suitability_map(
      result$grid,
      data,
      file.path(output, "two_point_environmental_similarity_map.png"),
      paste0(species_name, " TWO-POINT ENVIRONMENTAL SIMILARITY (exploratory only)")
    )
    reference_table <- data.frame(
      point = seq_len(2L),
      lon = data$lon[data$response == 1],
      lat = data$lat[data$response == 1],
      result$reference_values,
      check.names = FALSE
    )
    utils::write.csv(
      reference_table,
      file.path(output, "two_point_environmental_references.csv"),
      row.names = FALSE
    )
    warning_text <- c(
      "TWO-POINT ENVIRONMENTAL SIMILARITY — EXPLORATORY OUTPUT ONLY",
      paste0("Species: ", species_name),
      "Independent presence cells: 2",
      paste0("Environmental variables: ", paste(result$variables, collapse = ", ")),
      "Method: similarity = exp(-0.5 * D^2), where D is the standardized environmental distance to the nearer reference point.",
      "This is not a fitted biomod2 species distribution model.",
      "No pseudo-absence, cross-validation, AUC or TSS result was produced.",
      "Do not present this output as a formally validated distribution prediction."
    )
    writeLines(warning_text, file.path(output, "TWO_POINT_EXPLORATORY_WARNING.txt"), useBytes = TRUE)
    summary$status <- "exploratory_two_point_environmental_similarity"
    summary$exploratory_only <- TRUE
    summary$formal_validation <- FALSE
    summary$variables <- result$variables
    summary$method <- "nearest-reference standardized environmental similarity"
    summary$output_raster <- "two_point_environmental_similarity.tif"
    summary$output_map <- "two_point_environmental_similarity_map.png"
    summary$warning <- "2 independent presence cells; environmental similarity only, not an SDM"
    jsonlite::write_json(summary, file.path(output, "summary.json"), pretty = TRUE, auto_unbox = TRUE)
    say("2点环境相似性探索图已生成；该图不是正式物种分布模型预测。")
    return(summary)
  }

  if (policy$tiny_mode) {
    say("警告：启用极小样本探索性模式；结果不可用于正式精度结论。")
  }

  species_env <- env
  max_for_tier <- switch(
    policy$tier,
    two_point = 2L,
    tiny = 2L,
    exploratory = 3L,
    small = 5L,
    standard = as.integer(cfg$max_variables)
  )
  if (terra::nlyr(species_env) > max_for_tier) species_env <- species_env[[seq_len(max_for_tier)]]
  model_dir <- file.path(output, "biomod_workspace")
  dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

  presence_only <- cfg$observation_type == "presence_only" || n_absence == 0
  formatted <- BIOMOD_FormatingData(
    resp.name = safe_name(species_name),
    resp.var = data$response,
    resp.xy = data[, c("lon", "lat")],
    expl.var = species_env,
    dir.name = model_dir,
    PA.nb.rep = if (presence_only) {
      if (policy$tiny_mode) 1L else as.integer(cfg$pa_repetitions)
    } else 0,
    PA.nb.absences = if (policy$tiny_mode) min(200L, as.integer(cfg$pa_absences)) else as.integer(cfg$pa_absences),
    PA.strategy = if (presence_only) "random" else NULL,
    na.rm = TRUE,
    filter.raster = TRUE,
    seed.val = as.integer(cfg$seed)
  )

  cv_args <- list(
    bm.format = formatted,
    modeling.id = "BiomodStudio",
    models = policy$algorithms,
    CV.strategy = policy$cv,
    CV.nb.rep = if (policy$tiny_mode) 1L else as.integer(cfg$cv_repetitions),
    CV.do.full.models = TRUE,
    OPT.strategy = "bigboss",
    metric.eval = c("TSS", "AUCroc"),
    var.import = if (policy$tiny_mode) 0 else 3,
    nb.cpu = as.integer(cfg$cpu),
    seed.val = as.integer(cfg$seed)
  )
  if (policy$cv == "random") {
    cv_args$CV.perc <- if (policy$tiny_mode) 2 / 3 else as.numeric(cfg$cv_training_percent) / 100
  }
  if (policy$cv == "kfold") cv_args$CV.k <- min(5L, max(2L, floor(n_presence / 3)))
  if (policy$cv == "strat") cv_args$CV.strat <- "both"

  model <- do.call(BIOMOD_Modeling, cv_args)
  evaluations <- get_evaluations(model)
  utils::write.csv(evaluations, file.path(output, "model_evaluations.csv"), row.names = FALSE)

  models_for_projection <- "all"
  if (policy$tiny_mode) {
    built_models <- get_built_models(model)
    models_for_projection <- grep("_allData_allRun_", built_models, value = TRUE)
    if (!length(models_for_projection)) {
      stop("极小样本模式没有成功建立可用于投影的全数据模型。")
    }
  }

  projection_args <- list(
    bm.mod = model,
    proj.name = "current",
    new.env = species_env,
    models.chosen = models_for_projection,
    build.clamping.mask = TRUE,
    nb.cpu = as.integer(cfg$cpu),
    seed.val = as.integer(cfg$seed)
  )
  if (!policy$tiny_mode) projection_args$metric.binary <- "TSS"
  projection <- do.call(BIOMOD_Projection, projection_args)
  single_predictions <- get_predictions(projection)
  terra::writeRaster(single_predictions, file.path(output, "single_model_predictions.tif"), overwrite = TRUE)

  if (policy$tiny_mode) {
    exploratory_grid <- if (terra::nlyr(single_predictions) == 1L) {
      single_predictions[[1]]
    } else {
      terra::app(single_predictions, mean, na.rm = TRUE)
    }
    names(exploratory_grid) <- "tiny_sample_exploratory_mean"
    terra::writeRaster(
      exploratory_grid,
      file.path(output, "tiny_sample_exploratory_mean.tif"),
      overwrite = TRUE
    )
    write_suitability_map(
      exploratory_grid,
      data,
      file.path(output, "tiny_sample_exploratory_map.png"),
      paste0(species_name, " EXPLORATORY ONLY (n=", n_presence, "; not for formal inference)")
    )
    warning_text <- c(
      "EXTREME SMALL-SAMPLE EXPLORATORY OUTPUT",
      paste0("Species: ", species_name),
      paste0("Independent presence cells: ", n_presence),
      paste0("Models successfully projected: ", paste(models_for_projection, collapse = ", ")),
      paste0("Environmental variables: ", paste(names(species_env), collapse = ", ")),
      "This map is an exploratory environmental extrapolation only.",
      "AUC/TSS values are not reliable with 3-4 independent presence cells.",
      "Do not present this output as a formally validated species distribution model."
    )
    writeLines(warning_text, file.path(output, "EXPLORATORY_WARNING.txt"), useBytes = TRUE)
    summary$status <- "exploratory_tiny_sample_map"
    summary$exploratory_only <- TRUE
    summary$formal_validation <- FALSE
    summary$variables <- names(species_env)
    summary$models_projected <- models_for_projection
    summary$warning <- "3-4 independent presence cells; not for formal inference"
    jsonlite::write_json(summary, file.path(output, "summary.json"), pretty = TRUE, auto_unbox = TRUE)
    say("极小样本探索性预测图已生成；请勿作为正式模型精度结论。")
    return(summary)
  }

  ensemble_ok <- tryCatch({
    ensemble <- BIOMOD_EnsembleModeling(
      bm.mod = model,
      models.chosen = "all",
      em.by = "all",
      em.algo = c("EMmean", "EMwmean", "EMcv", "EMca"),
      metric.select = "TSS",
      metric.select.thresh = as.numeric(cfg$ensemble_tss),
      metric.eval = c("TSS", "AUCroc"),
      nb.cpu = as.integer(cfg$cpu),
      seed.val = as.integer(cfg$seed)
    )
    ensemble_projection <- BIOMOD_EnsembleForecasting(
      bm.em = ensemble,
      bm.proj = projection,
      models.chosen = "all",
      metric.binary = "TSS",
      nb.cpu = as.integer(cfg$cpu)
    )
    ensemble_predictions <- get_predictions(ensemble_projection)
    terra::writeRaster(ensemble_predictions, file.path(output, "ensemble_predictions.tif"), overwrite = TRUE)
    mean_index <- grep("EMwmean|EMmean", names(ensemble_predictions), ignore.case = TRUE)
    if (!length(mean_index)) mean_index <- 1L
    mean_grid <- ensemble_predictions[[mean_index[[1]]]]
    terra::writeRaster(mean_grid, file.path(output, "ensemble_mean.tif"), overwrite = TRUE)
    write_suitability_map(mean_grid, data, file.path(output, "ensemble_suitability.png"),
                          paste0(species_name, " ensemble suitability"))
    TRUE
  }, error = function(e) {
    say("集成模型不可用，保留单模型结果：", conditionMessage(e))
    FALSE
  })

  if (ensemble_ok) {
    summary$status <- "modelled_with_ensemble"
  } else {
    summary$status <- "modelled_without_ensemble"
  }

  summary$variables <- names(species_env)
  jsonlite::write_json(summary, file.path(output, "summary.json"), pretty = TRUE, auto_unbox = TRUE)
  summary
}

say("BiomodStudio backend started; biomod2 ", as.character(packageVersion("biomod2")))
occurrences <- read_occurrences(cfg$occurrence_file)
species_tables <- build_species_tables(occurrences, cfg)
environment <- load_environment(cfg)
environment <- select_environment(environment, cfg)
say("环境变量数量：", terra::nlyr(environment), "；物种数量：", length(species_tables))

results <- lapply(names(species_tables), function(sp) {
  tryCatch(run_species(sp, species_tables[[sp]], environment, cfg), error = function(e) {
    say("物种 ", sp, " 失败：", conditionMessage(e))
    output <- file.path(cfg$output_dir, safe_name(sp))
    dir.create(output, recursive = TRUE, showWarnings = FALSE)
    failure <- list(species = sp, status = "failed", error = conditionMessage(e))
    jsonlite::write_json(failure, file.path(output, "summary.json"), pretty = TRUE, auto_unbox = TRUE)
    failure
  })
})
names(results) <- names(species_tables)
jsonlite::write_json(results, file.path(cfg$output_dir, "run_summary.json"), pretty = TRUE, auto_unbox = TRUE)
failed <- vapply(results, function(result) identical(result$status, "failed"), logical(1))
if (any(failed)) {
  say("任务结束，但有物种建模失败：", paste(names(results)[failed], collapse = ", "))
  quit(save = "no", status = 1L, runLast = FALSE)
}
say("全部任务成功结束。")
