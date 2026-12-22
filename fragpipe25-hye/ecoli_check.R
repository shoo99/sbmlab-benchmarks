## Why is the FragDIA E. coli ratio above +2? Shared E. coli proteins: FragDIA vs DIA-NN 2.3.2 log2(B/A), split by intensity in condition A,
## and the B-side vs A-side contributions (mean log2 in A and in B, each centred on the human median of that table).
suppressPackageStartupMessages(library(data.table))
sp1 <- function(s) { s <- unique(regmatches(s, gregexpr("_(HUMAN|YEAST|ECOLI)\\b", s))[[1]]); s <- c(`_HUMAN`="Human",`_YEAST`="Yeast",`_ECOLI`="Ecoli")[s]; if (length(s) == 1) unname(s) else NA_character_ }
side <- function(m, sp) { A <- grep("Condition_A", colnames(m)); B <- grep("Condition_B", colnames(m)); m[m == 0] <- NA; m <- log2(m)
  ok <- rowSums(!is.na(m[, A])) >= 2 & rowSums(!is.na(m[, B])) >= 2
  a <- rowMeans(m[, A], na.rm = TRUE); b <- rowMeans(m[, B], na.rm = TRUE); h <- sp %in% "Human" & ok
  data.table(a = a - median(a[h]), b = b - median(b[h]), ok = ok, sp = sp, nA = rowSums(!is.na(m[, A])), nB = rowSums(!is.na(m[, B]))) }
fp <- fread("swath_fragdia_combined_protein.tsv"); fs <- vapply(paste(fp$Protein, fp$`Indistinguishable Proteins`), sp1, "")
F <- cbind(acc = fp$`Protein ID`, side(as.matrix(fp[, grep("MaxLFQ Intensity$", names(fp)), with = FALSE]), fs))
d <- fread("../diann-hye/report.pg_matrix.tsv"); ds <- vapply(d$Protein.Names, sp1, "")
D <- cbind(acc = d$Protein.Group, side(as.matrix(d[, grep("Condition_", names(d)), with = FALSE]), ds))
D <- D[, .(acc = unlist(strsplit(acc, ";"))), by = setdiff(names(D), "acc")]
j <- merge(F[ok & sp == "Ecoli"], D[ok & sp == "Ecoli"], by = "acc", suffixes = c(".fp", ".dn"))[!duplicated(acc)]
j[, `:=`(fc.fp = b.fp - a.fp, fc.dn = b.dn - a.dn)]
cat("shared E. coli", nrow(j), "\n")
cat(sprintf("median log2(B/A): FragDIA %.3f, DIA-NN %.3f; median difference FragDIA - DIA-NN: A side %.3f, B side %.3f\n",
  median(j$fc.fp), median(j$fc.dn), median(j$a.fp - j$a.dn), median(j$b.fp - j$b.dn)))
j[, q := cut(a.dn, quantile(a.dn, 0:4 / 4), include.lowest = TRUE, labels = c("A lowest 25%", "2nd", "3rd", "A highest 25%"))]
print(j[, .(n = .N, FragDIA_median = round(median(fc.fp), 2), DIANN_median = round(median(fc.dn), 2), FragDIA_within = round(mean(abs(fc.fp - 2) <= .5), 2), DIANN_within = round(mean(abs(fc.dn - 2) <= .5), 2), A_all3_FragDIA = round(mean(nA.fp == 3), 2)), by = q][order(q)])
for (s in c("Human", "Yeast")) { k <- merge(F[ok & sp == s], D[ok & sp == s], by = "acc", suffixes = c(".fp", ".dn"))[!duplicated(acc)]
  cat(sprintf("%s shared %d: median log2 FragDIA %.3f DIA-NN %.3f\n", s, nrow(k), median(k$b.fp - k$a.fp), median(k$b.dn - k$a.dn))) }
