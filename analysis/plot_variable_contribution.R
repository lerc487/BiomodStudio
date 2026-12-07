#!/usr/bin/env Rscript

# BiomodStudio / biomod2 环境变量贡献率箱线图
#
# 用法：
# Rscript plot_variable_contribution.R <物种结果目录或运行目录> [输出目录] [TSS阈值] [AUC阈值] [显示变量数]
#
# 示例：
# Rscript plot_variable_contribution.R "C:/biomod_out/Target_species"
# Rscript plot_variable_contribution.R "C:/biomod_out/Target_species" "C:/biomod_out/Target_species/contribution" 0.75 0.80 8
#
# 如果不希望按评价指标筛选，可将两个阈值都写成 NA：
# Rscript plot_variable_contribution.R "C:/biomod_out/Target_species" "C:/output" NA NA 0

options(stringsAsFactors = FALSE, warn = 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop(
    paste0(
      "用法：Rscript plot_variable_contribution.R <物种结果目录或运行目录> ",
      "[输出目录] [TSS阈值] [AUC阈值] [显示变量数]\n",
      "示例：Rscript plot_variable_contribution.R \"C:/biomod_out/Target_species\""
    )
  )
}

input_path <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
default_output <- if (dir.exists(input_path)) {
  file.path(input_path, "variable_contribution_analysis")
} else {
  file.path(dirname(input_path), "variable_contribution_analysis")
}
output_dir <- if (length(args) >= 2L && nzchar(args[[2]])) args[[2]] else default_output
tss_threshold <- if (length(args) >= 3L) suppressWarnings(as.numeric(args[[3]])) else 0.75
auc_threshold <- if (length(args) >= 4L) suppressWarnings(as.numeric(args[[4]])) else 0.80
top_n <- if (length(args) >= 5L) suppressWarnings(as.integer(args[[5]])) else 0L

if (is.na(top_n) || top_n < 0L) top_n <- 0L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

say <- function(...) {
  cat(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ..., "\n", sep = "")
  flush.console()
}

load_saved_object <- function(path) {
  env <- new.env(parent = emptyenv())
  loaded <- load(path, envir = env)
  if (!length(loaded)) stop("文件中没有可读取的R对象：", path)
  get(loaded[[1]], envir = env, inherits = FALSE)
}

choose_latest <- function(paths, label) {
  if (!length(paths)) return(NA_character_)
  info <- file.info(paths)
  chosen <- paths[[which.max(info$mtime)]]
  if (length(paths) > 1L) {
    say("发现", length(paths), "个", label, "文件，自动使用修改时间最新的文件：", chosen)
  }
  chosen
}

locate_files <- function(path) {
  if (file.exists(path) && !dir.exists(path)) {
    if (basename(path) == "variables.importance") {
      return(list(importance = path, evaluation = file.path(dirname(path), "models.evaluation")))
    }
    if (grepl("\\.csv$", path, ignore.case = TRUE)) {
      return(list(importance_csv = path, evaluation_csv = NA_character_))
    }
    stop("输入文件必须是 variables.importance 或CSV：", path)
  }

  importance_files <- list.files(
    path,
    pattern = "^variables\\.importance$",
    recursive = TRUE,
    full.names = TRUE,
    include.dirs = FALSE,
    all.files = TRUE
  )
  importance_file <- choose_latest(importance_files, "variables.importance")
  if (!is.na(importance_file)) {
    return(list(
      importance = importance_file,
      evaluation = file.path(dirname(importance_file), "models.evaluation")
    ))
  }

  csv_candidates <- list.files(
    path,
    pattern = "^(variable_importance_raw|variables_importance|variable_importance)\\.csv$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE,
    all.files = TRUE
  )
  csv_file <- choose_latest(csv_candidates, "变量重要性CSV")
  if (!is.na(csv_file)) {
    eval_candidates <- list.files(
      dirname(csv_file),
      pattern = "^(model_evaluations|models_evaluation|evaluation)\\.csv$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    return(list(
      importance_csv = csv_file,
      evaluation_csv = choose_latest(eval_candidates, "模型评价CSV")
    ))
  }

  stop(
    "在输入目录中找不到 variables.importance 或变量重要性CSV。\n",
    "请确认建模时 var.import 大于0，并选择包含 .BIOMOD_DATA 的物种结果目录。"
  )
}

array_importance_to_long <- function(x) {
  if (length(dim(x)) < 4L) stop("无法识别 variables.importance 的数组维度。")
  dn <- dimnames(x)
  if (is.null(dn) || any(vapply(dn[seq_len(4L)], is.null, logical(1)))) {
    stop("variables.importance 缺少变量、算法、运行或伪缺失维度名称。")
  }
  grid <- expand.grid(dn, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  names(grid)[seq_len(min(4L, ncol(grid)))] <- c("variable", "algorithm", "run", "pa")
  grid$importance <- as.numeric(x)
  grid[, c("variable", "algorithm", "run", "pa", "importance")]
}

pick_column <- function(data, candidates, required = TRUE) {
  simplified <- tolower(gsub("[^[:alnum:]]", "", names(data)))
  wanted <- tolower(gsub("[^[:alnum:]]", "", candidates))
  index <- match(wanted, simplified, nomatch = 0L)
  index <- index[index > 0L]
  if (length(index)) return(names(data)[index[[1]]])
  if (required) stop("缺少列：", paste(candidates, collapse = " / "))
  NA_character_
}

dataframe_importance_to_long <- function(x) {
  variable_col <- pick_column(x, c("expl.var", "variable", "environmental_variable", "factor"))
  algorithm_col <- pick_column(x, c("algo", "algorithm", "model"))
  run_col <- pick_column(x, c("run", "cv_run", "repetition"))
  pa_col <- pick_column(x, c("PA", "pa", "pseudo_absence"))
  importance_col <- pick_column(x, c("var.imp", "importance", "variable_importance"))
  data.frame(
    variable = as.character(x[[variable_col]]),
    algorithm = as.character(x[[algorithm_col]]),
    run = as.character(x[[run_col]]),
    pa = as.character(x[[pa_col]]),
    importance = suppressWarnings(as.numeric(x[[importance_col]])),
    stringsAsFactors = FALSE
  )
}

array_evaluation_to_long <- function(x) {
  if (length(dim(x)) < 5L) stop("无法识别 models.evaluation 的数组维度。")
  dn <- dimnames(x)
  if (is.null(dn) || any(vapply(dn[seq_len(5L)], is.null, logical(1)))) {
    stop("models.evaluation 缺少评价指标、数据集、算法、运行或伪缺失维度名称。")
  }
  grid <- expand.grid(dn, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  names(grid)[seq_len(5L)] <- c("metric", "dataset", "algorithm", "run", "pa")
  grid$score <- as.numeric(x)
  grid
}

evaluation_long_to_scores <- function(x) {
  dataset_values <- unique(as.character(x$dataset))
  preferred <- c("validation", "testingdata", "testing", "evaluation", "calibration")
  normalized <- tolower(gsub("[^[:alnum:]]", "", dataset_values))
  selected_dataset <- NA_character_
  for (candidate in preferred) {
    hit <- which(normalized == candidate)
    if (length(hit)) {
      selected_dataset <- dataset_values[hit[[1]]]
      break
    }
  }
  if (is.na(selected_dataset)) stop("模型评价结果中找不到验证集或测试集分数。")
  say("用于筛选模型的评价数据集：", selected_dataset)
  x <- x[as.character(x$dataset) == selected_dataset, , drop = FALSE]
  metric_norm <- toupper(gsub("[^[:alnum:]]", "", x$metric))
  tss <- x[metric_norm == "TSS", c("algorithm", "run", "pa", "score"), drop = FALSE]
  auc <- x[metric_norm %in% c("ROC", "AUC", "AUCROC"), c("algorithm", "run", "pa", "score"), drop = FALSE]
  names(tss)[4] <- "TSS"
  names(auc)[4] <- "AUC"
  merge(tss, auc, by = c("algorithm", "run", "pa"), all = TRUE)
}

dataframe_evaluation_to_scores <- function(x) {
  algorithm_col <- pick_column(x, c("algo", "algorithm", "model"))
  run_col <- pick_column(x, c("run", "cv_run", "repetition"))
  pa_col <- pick_column(x, c("PA", "pa", "pseudo_absence"))
  metric_col <- pick_column(x, c("metric.eval", "metric", "evaluation_metric"))
  score_col <- pick_column(x, c("validation", "Testing.data", "testing", "evaluation", "calibration"))
  say("用于筛选模型的评价列：", score_col)
  metric_norm <- toupper(gsub("[^[:alnum:]]", "", x[[metric_col]]))
  base <- data.frame(
    algorithm = as.character(x[[algorithm_col]]),
    run = as.character(x[[run_col]]),
    pa = as.character(x[[pa_col]]),
    metric = metric_norm,
    score = suppressWarnings(as.numeric(x[[score_col]])),
    stringsAsFactors = FALSE
  )
  tss <- base[base$metric == "TSS", c("algorithm", "run", "pa", "score"), drop = FALSE]
  auc <- base[base$metric %in% c("ROC", "AUC", "AUCROC"), c("algorithm", "run", "pa", "score"), drop = FALSE]
  names(tss)[4] <- "TSS"
  names(auc)[4] <- "AUC"
  merge(tss, auc, by = c("algorithm", "run", "pa"), all = TRUE)
}

read_csv_flexible <- function(path) {
  tryCatch(
    utils::read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    error = function(e) utils::read.csv(path, check.names = FALSE)
  )
}

files <- locate_files(input_path)

if (!is.null(files$importance)) {
  say("读取变量重要性：", files$importance)
  importance_object <- load_saved_object(files$importance)
  importance <- if (is.array(importance_object)) {
    array_importance_to_long(importance_object)
  } else if (is.data.frame(importance_object)) {
    dataframe_importance_to_long(importance_object)
  } else {
    stop("不支持的变量重要性对象类型：", paste(class(importance_object), collapse = ", "))
  }
} else {
  say("读取变量重要性CSV：", files$importance_csv)
  importance <- dataframe_importance_to_long(read_csv_flexible(files$importance_csv))
}

importance <- importance[
  is.finite(importance$importance) & importance$importance >= 0 &
    !grepl("full|allrun|alldata", importance$run, ignore.case = TRUE),
  ,
  drop = FALSE
]
if (!nrow(importance)) stop("排除Full/allData模型和无效值后，没有可用的变量重要性记录。")

evaluation <- NULL
if (!is.null(files$evaluation) && file.exists(files$evaluation)) {
  say("读取模型评价：", files$evaluation)
  evaluation_object <- load_saved_object(files$evaluation)
  evaluation <- if (is.array(evaluation_object)) {
    evaluation_long_to_scores(array_evaluation_to_long(evaluation_object))
  } else if (is.data.frame(evaluation_object)) {
    dataframe_evaluation_to_scores(evaluation_object)
  } else {
    stop("不支持的模型评价对象类型：", paste(class(evaluation_object), collapse = ", "))
  }
} else if (!is.null(files$evaluation_csv) && !is.na(files$evaluation_csv) && file.exists(files$evaluation_csv)) {
  say("读取模型评价CSV：", files$evaluation_csv)
  evaluation <- dataframe_evaluation_to_scores(read_csv_flexible(files$evaluation_csv))
}

importance$model_id <- paste(importance$algorithm, importance$run, importance$pa, sep = "|")
total_model_count <- length(unique(importance$model_id))

if (is.finite(tss_threshold) || is.finite(auc_threshold)) {
  if (is.null(evaluation) || !nrow(evaluation)) {
    stop(
      "设置了TSS/AUC阈值，但找不到可用的模型评价结果。\n",
      "如需绘制所有模型，请将TSS和AUC阈值都设为NA。"
    )
  }
  keep <- rep(TRUE, nrow(evaluation))
  if (is.finite(tss_threshold)) keep <- keep & is.finite(evaluation$TSS) & evaluation$TSS > tss_threshold
  if (is.finite(auc_threshold)) keep <- keep & is.finite(evaluation$AUC) & evaluation$AUC > auc_threshold
  qualified <- evaluation[keep, , drop = FALSE]
  qualified$model_id <- paste(qualified$algorithm, qualified$run, qualified$pa, sep = "|")
  if (!nrow(qualified)) {
    stop(
      "没有模型同时满足筛选条件：TSS > ", tss_threshold,
      " 且 AUC > ", auc_threshold, "。\n",
      "请检查模型结果；不要为了出图而擅自降低论文设定阈值。"
    )
  }
  importance <- importance[importance$model_id %in% qualified$model_id, , drop = FALSE]
} else {
  qualified <- unique(importance[, c("algorithm", "run", "pa", "model_id")])
  qualified$TSS <- NA_real_
  qualified$AUC <- NA_real_
}

if (!nrow(importance)) stop("评价指标筛选后没有匹配到变量重要性记录。")

# 新版biomod2会为同一个变量和模型保存多次置换结果。
# 先在“变量×算法×CV×PA”内部取置换均值，避免重复次数改变百分比总和。
importance <- stats::aggregate(
  x = list(importance = importance$importance),
  by = list(
    variable = importance$variable,
    algorithm = importance$algorithm,
    run = importance$run,
    pa = importance$pa,
    model_id = importance$model_id
  ),
  FUN = function(v) mean(v, na.rm = TRUE)
)

# biomod2的重要性是1-cor，不天然等于百分比。这里在每个算法×CV×PA模型内部归一化。
model_sums <- ave(importance$importance, importance$model_id, FUN = function(v) sum(v, na.rm = TRUE))
importance <- importance[is.finite(model_sums) & model_sums > 0, , drop = FALSE]
model_sums <- ave(importance$importance, importance$model_id, FUN = function(v) sum(v, na.rm = TRUE))
importance$contribution_percent <- importance$importance / model_sums * 100

pretty_variable <- function(x) {
  x <- sub("^bio_([0-9]+)$", "bio\\1", x, ignore.case = TRUE)
  x <- sub("^bio([0-9]+)$", "bio\\1", x, ignore.case = TRUE)
  x
}
importance$variable_label <- pretty_variable(importance$variable)

summarize_one <- function(data) {
  values <- data$contribution_percent
  data.frame(
    variable = data$variable_label[[1]],
    n = length(values),
    mean = mean(values),
    median = stats::median(values),
    q25 = as.numeric(stats::quantile(values, 0.25, names = FALSE)),
    q75 = as.numeric(stats::quantile(values, 0.75, names = FALSE)),
    min = min(values),
    max = max(values),
    stringsAsFactors = FALSE
  )
}
summary_list <- lapply(split(importance, importance$variable_label), summarize_one)
summary_table <- do.call(rbind, summary_list)
summary_table <- summary_table[order(summary_table$median, decreasing = TRUE), , drop = FALSE]
row.names(summary_table) <- NULL

if (top_n > 0L && nrow(summary_table) > top_n) {
  shown_variables <- head(summary_table$variable, top_n)
  plot_data <- importance[importance$variable_label %in% shown_variables, , drop = FALSE]
  say("图中只显示中位贡献率最高的", top_n, "个变量；CSV仍保留全部变量。")
} else {
  shown_variables <- summary_table$variable
  plot_data <- importance
}
plot_data$variable_label <- factor(plot_data$variable_label, levels = shown_variables)

utils::write.csv(
  importance,
  file.path(output_dir, "variable_contribution_long.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
utils::write.csv(
  summary_table,
  file.path(output_dir, "variable_contribution_summary.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
utils::write.csv(
  qualified,
  file.path(output_dir, "qualified_model_scores.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("缺少R包ggplot2。请安装后重新运行：install.packages('ggplot2')")
}

font_family <- if (.Platform$OS.type == "windows") "SimSun" else "sans"
p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = variable_label, y = contribution_percent)) +
  ggplot2::geom_boxplot(
    width = 0.64,
    fill = "#7FC8DF",
    color = "black",
    linewidth = 0.65,
    outlier.shape = 16,
    outlier.size = 1.4
  ) +
  ggplot2::scale_y_continuous(
    limits = c(0, NA),
    expand = ggplot2::expansion(mult = c(0, 0.08))
  ) +
  ggplot2::labs(x = "环境因子", y = "相对贡献率（%）") +
  ggplot2::theme_bw(base_size = 13, base_family = font_family) +
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.7),
    axis.title = ggplot2::element_text(size = 14),
    axis.text = ggplot2::element_text(size = 12, color = "black"),
    axis.ticks = ggplot2::element_line(color = "black"),
    plot.margin = ggplot2::margin(12, 16, 12, 12)
  )

png_path <- file.path(output_dir, "variable_contribution_boxplot.png")
pdf_path <- file.path(output_dir, "variable_contribution_boxplot.pdf")
ggplot2::ggsave(png_path, plot = p, width = 9.2, height = 6.6, units = "in", dpi = 300, bg = "white")
tryCatch(
  ggplot2::ggsave(pdf_path, plot = p, width = 9.2, height = 6.6, units = "in", device = grDevices::cairo_pdf),
  error = function(e) {
    warning("PDF输出失败，但PNG已经生成：", conditionMessage(e))
  }
)

qualified_count <- length(unique(importance$model_id))
top_rows <- head(summary_table, min(5L, nrow(summary_table)))
ranking_text <- paste0(
  seq_len(nrow(top_rows)), ". ", top_rows$variable,
  "：中位贡献率", sprintf("%.2f", top_rows$median),
  "%（四分位范围", sprintf("%.2f", top_rows$q25), "–", sprintf("%.2f", top_rows$q75), "%）"
)
widest <- summary_table[[which.max(summary_table$q75 - summary_table$q25), "variable"]]
mean_order <- summary_table[order(summary_table$mean, decreasing = TRUE), , drop = FALSE]
top_two_cumulative <- sum(head(mean_order$mean, min(2L, nrow(mean_order))))

analysis_lines <- c(
  "环境因子相对贡献率分析",
  "",
  paste0("输入路径：", input_path),
  paste0("变量重要性来源：", if (!is.null(files$importance)) files$importance else files$importance_csv),
  paste0("模型筛选条件：TSS > ", tss_threshold, "；AUC > ", auc_threshold),
  paste0("筛选前有效模型数：", total_model_count),
  paste0("筛选后用于分析的模型数：", qualified_count),
  paste0("参与分析的环境变量数：", nrow(summary_table)),
  "",
  "按中位贡献率排序：",
  ranking_text,
  "",
  paste0(
    "按平均相对贡献率计算，前两位环境因子的累计贡献率约为",
    sprintf("%.2f", top_two_cumulative), "%。"
  ),
  paste0(
    widest,
    "的四分位距最大，说明其重要性在不同算法、交叉验证或伪缺失重复之间的波动相对较大。"
  ),
  "箱线图反映的是模型预测中的相对影响及模型间不确定性，不能单独证明环境因子与物种分布之间存在因果关系。"
)
writeLines(analysis_lines, file.path(output_dir, "variable_contribution_analysis.txt"), useBytes = TRUE)

say("分析完成。")
say("箱线图PNG：", png_path)
say("箱线图PDF：", pdf_path)
say("贡献率汇总：", file.path(output_dir, "variable_contribution_summary.csv"))
say("自动分析文字：", file.path(output_dir, "variable_contribution_analysis.txt"))
