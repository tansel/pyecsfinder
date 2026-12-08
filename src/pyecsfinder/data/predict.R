#!/usr/bin/env Rscript
# Rscript backend for pyecsfinder.classify: P(TP) for each row of a feature CSV.
# Usage: Rscript predict.R <model.rds> <features.csv> <out.csv>
# Applies the same input repairs as RF/predictions_ECSFinder.R and selects the
# TP column by name.
suppressPackageStartupMessages(library(caret))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
model <- readRDS(args[1])
x <- read.csv(args[2], stringsAsFactors = FALSE)
feats <- model$finalModel$xNames
x$log_min_evalue[is.infinite(x$log_min_evalue)] <- -1e6
x$covarying_bp[is.na(x$covarying_bp)] <- 0
p <- predict(model, newdata = x[feats], type = "prob")
if (!"TP" %in% colnames(p)) stop("model has no TP class")
write.csv(data.frame(row = x$row, probability = sprintf("%.17g", p[, "TP"])),
          args[3], row.names = FALSE, quote = FALSE)
