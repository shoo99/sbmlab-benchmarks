## Does reusing .quant with the mass accuracy and window fixed to the full run's values reproduce the full run?
suppressPackageStartupMessages(library(data.table))
rd <- function(f) { x <- fread(f, sep = "\t"); cc <- sort(grep("Condition_", names(x), value = TRUE)); m <- as.matrix(x[, cc, with = FALSE]); rownames(m) <- x$Protein.Group; m[m == 0] <- NA
  list(m = log2(m), n = x$Protein.Names) }
full <- rd("../diann-2.7-hye/report.pg_matrix.tsv")
E <- c(HUMAN = 0, YEAST = -1, ECOLI = 2)
for (k in c("full", "default", "default_fixed14")) {
  l <- if (k == "full") full else rd(paste0(k, ".pg_matrix.tsv")); m <- l$m
  st <- fread(if (k == "full") "../diann-2.7-hye/report.stats.tsv" else paste0(k, ".stats.tsv"))
  ok <- rowSums(!is.na(m[, 1:3])) >= 2 & rowSums(!is.na(m[, 4:6])) >= 2; fc <- rowMeans(m[, 4:6], na.rm = TRUE) - rowMeans(m[, 1:3], na.rm = TRUE)
  g <- intersect(rownames(m), rownames(full$m)); d <- abs(m[g, ] - full$m[g, ])
  cat(k, ": groups", nrow(m), "| shared with full", length(g), "| proteins/run", round(mean(st$Proteins.Identified), 1), "| cells differing in NA", sum(is.na(m[g, ]) != is.na(full$m[g, ])),
      "| |dlog2| median", signif(median(d, na.rm = TRUE), 3), "max", signif(max(d, na.rm = TRUE), 3), "\n")
  for (s in names(E)) { i <- ok & grepl(paste0("_", s), l$n); cat(sprintf("   %s n=%d median %.3f within %.1f%%\n", s, sum(i), median(fc[i]), 100 * mean(abs(fc[i] - E[[s]]) <= .5))) }
}
