args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Expected destination library and private source library")
destination <- gsub("\\\\", "/", args[[1]])
if (!dir.exists(destination)) stop("Destination library does not exist: ", destination)
private_source <- gsub("\\\\", "/", args[[2]])
source_libraries <- unique(c(private_source, .libPaths()))

roots <- c(
  "biomod2", "terra", "raster", "sp", "dismo", "jsonlite", "ggplot2", "dplyr",
  "gam", "mgcv", "gbm", "mda", "randomForest", "rpart", "earth",
  "maxnet", "nnet", "pROC", "PresenceAbsence", "caret", "foreach",
  "doParallel", "checkmate", "tidyr", "purrr", "rlang", "ENMeval"
)

installed <- installed.packages(lib.loc = source_libraries)
available <- intersect(roots, rownames(installed))
queue <- available
seen <- character()

while (length(queue)) {
  pkg <- queue[[1]]
  queue <- queue[-1]
  if (pkg %in% seen || !(pkg %in% rownames(installed))) next
  seen <- c(seen, pkg)
  fields <- installed[pkg, c("Depends", "Imports", "LinkingTo"), drop = TRUE]
  deps <- unlist(strsplit(paste(fields[!is.na(fields)], collapse = ","), ","))
  deps <- trimws(gsub("\\s*\\(.*?\\)", "", deps))
  deps <- setdiff(deps[nzchar(deps)], c("R", rownames(installed[installed[, "Priority"] %in% c("base", "recommended"), , drop = FALSE])))
  queue <- unique(c(queue, deps))
}

for (pkg in seen) {
  src <- find.package(pkg, lib.loc = source_libraries, quiet = TRUE)
  if (!nzchar(src)) next
  dst <- file.path(destination, pkg)
  if (dir.exists(dst)) next
  ok <- file.copy(src, destination, recursive = TRUE, copy.date = TRUE)
  if (!ok) stop("Failed to copy package: ", pkg)
  cat("Copied", pkg, "\n")
}

cat("Collected", length(seen), "R packages\n")
