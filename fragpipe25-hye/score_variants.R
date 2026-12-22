## Same scoring as score_fragdia.R for FragDIA report variants (combined_protein.tsv from other runs or report-from-parquet rewrites).
## usage: Rscript score_variants.R label=path [label=path ...]
suppressPackageStartupMessages(library(data.table))
EXPECT <- c(Human = 0, Yeast = -1, Ecoli = 2)
sp1 <- function(s) { s <- unique(regmatches(s, gregexpr("_(HUMAN|YEAST|ECOLI)\\b", s))[[1]]); s <- c(`_HUMAN`="Human",`_YEAST`="Yeast",`_ECOLI`="Ecoli")[s]; if (length(s) == 1) unname(s) else NA_character_ }
out <- rbindlist(lapply(commandArgs(TRUE), function(a) { lab <- sub("=.*", "", a); f <- sub("^[^=]*=", "", a); fp <- fread(f, sep = "\t")
  sp <- vapply(paste(fp$Protein, fp$`Indistinguishable Proteins`), sp1, "")
  rbindlist(lapply(c("MaxLFQ Intensity$", "_01 Intensity$"), function(pat) { m <- as.matrix(fp[, grep(pat, names(fp)), with = FALSE]); m[m == 0] <- NA; m <- log2(m)
    A <- grep("Condition_A", colnames(m)); B <- grep("Condition_B", colnames(m)); stopifnot(length(A) == 3, length(B) == 3)
    ok <- rowSums(!is.na(m[, A])) >= 2 & rowSums(!is.na(m[, B])) >= 2 & !is.na(sp); fc <- rowMeans(m[, B], na.rm = TRUE) - rowMeans(m[, A], na.rm = TRUE)
    data.table(sp = sp[ok], fc = fc[ok])[, .(n = .N, median = round(median(fc), 3), IQR = round(IQR(fc), 3), within_0.5 = round(mean(abs(fc - EXPECT[sp]) <= .5), 3)), by = sp][, `:=`(set = lab, column = sub("\\$", "", pat))] })) }))
print(out[order(set, column, match(sp, names(EXPECT)))])
