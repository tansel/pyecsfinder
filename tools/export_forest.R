#!/usr/bin/env Rscript
# Export the published random forest so Python can evaluate it.
#
# Writes, next to the package:
#   src/pyecsfinder/data/forest.tsv.gz  one line per node of each of the 500 trees
#   src/pyecsfinder/data/forest_check.tsv.gz  check rows with R's own TP votes
#
# Split points are written with 17 significant digits, so they round-trip to the
# same doubles in Python. The check rows are the 1,574 training rows, rows placed
# exactly on split points (where a <= against < error would show), and a sample
# outside the training range (ROUND_001_REVIEW F-4).
#
#   Rscript tools/export_forest.R   (from the project root; needs caret, randomForest)

suppressPackageStartupMessages({ library(caret); library(randomForest) })

model_path <- "assets/model/final_rf_model.rds"
out_dir <- "src/pyecsfinder/data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

m <- readRDS(model_path)
fm <- m$finalModel
feats <- fm$xNames
stopifnot(identical(levels(fm$y), c("FP", "TP")), fm$ntree == 500)

# --- the trees -------------------------------------------------------------
con <- gzfile(file.path(out_dir, "forest.tsv.gz"), "w")
writeLines(paste(c("tree", "node", "left", "right", "var", "split", "status", "prediction"),
                 collapse = "\t"), con)
for (k in seq_len(fm$ntree)) {
  t <- getTree(fm, k, labelVar = FALSE)
  lines <- sprintf("%d\t%d\t%d\t%d\t%d\t%.17g\t%d\t%d", k, seq_len(nrow(t)),
                   t[, "left daughter"], t[, "right daughter"], t[, "split var"],
                   t[, "split point"], t[, "status"], t[, "prediction"])
  writeLines(lines, con)
}
close(con)

# --- the check rows --------------------------------------------------------
train <- m$trainingData[, feats]
set.seed(20261017)
probe_rows <- list()
med <- as.data.frame(lapply(train, median))
for (j in seq_along(feats)) {
  splits <- unique(fm$forest$xbestsplit[fm$forest$bestvar == j])
  if (length(splits) > 200) splits <- sample(splits, 200)
  rows <- med[rep(1, length(splits)), , drop = FALSE]
  rows[[j]] <- splits
  probe_rows[[j]] <- rows
}
probes <- do.call(rbind, probe_rows)
lo <- sapply(train, min); hi <- sapply(train, max); span <- hi - lo
outside <- as.data.frame(lapply(seq_along(feats), function(j)
  runif(1000, lo[j] - span[j], hi[j] + span[j])))
names(outside) <- feats
check <- rbind(cbind(kind = "train", train), cbind(kind = "split", probes),
               cbind(kind = "outside", outside))
votes <- predict(fm, newdata = check[, feats], type = "vote", norm.votes = FALSE)[, "TP"]
check$tp_votes <- as.integer(votes)
caret_prob <- predict(m, newdata = check[, feats], type = "prob")[, "TP"]
stopifnot(all(abs(caret_prob - check$tp_votes / fm$ntree) < 1e-12))

con <- gzfile(file.path(out_dir, "forest_check.tsv.gz"), "w")
writeLines(paste(c("kind", feats, "tp_votes"), collapse = "\t"), con)
# Format each numeric column on its own: apply() over a data frame with a text
# column would coerce every value to text at 15 digits first, so the file would
# no longer hold the doubles R voted on.
cols <- c(list(check$kind), lapply(feats, function(f) sprintf("%.17g", check[[f]])),
          list(as.character(check$tp_votes)))
writeLines(do.call(paste, c(cols, sep = "\t")), con)
close(con)

# The file must read back to exactly the doubles R voted on.
back <- read.table(file.path(out_dir, "forest_check.tsv.gz"), sep = "\t", header = TRUE)
stopifnot(all(as.matrix(back[feats]) == as.matrix(check[feats])))
cat(sprintf("trees: %d, check rows: %d (train %d, split %d, outside %d)\n",
            fm$ntree, nrow(check), nrow(train), nrow(probes), nrow(outside)))
