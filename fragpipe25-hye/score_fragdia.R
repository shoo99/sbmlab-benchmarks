## Score the FragDIA (FragPipe 25.0, DIA-PredLib) protein table against the known HYE ratios with the same rules as ../diann-hye/score_diann.R:
## >=2 of 3 valid per condition, log2(B/A) from the mean of log2 values, within +/-0.5 of truth; species must be unambiguous
## (one species across Protein and Indistinguishable Proteins). Then the proteins quantified by FragDIA and by DIA-NN 2.3.2 / 2.7.0.
suppressPackageStartupMessages(library(data.table))
EXPECT <- c(Human = 0, Yeast = -1, Ecoli = 2)
sp1 <- function(s) { s <- unique(regmatches(s, gregexpr("_(HUMAN|YEAST|ECOLI)\\b", s))[[1]]); s <- c(`_HUMAN`="Human",`_YEAST`="Yeast",`_ECOLI`="Ecoli")[s]; if (length(s) == 1) unname(s) else NA_character_ }
fc_table <- function(m, species, acc, label) {
  A <- grep("Condition_A", colnames(m)); B <- grep("Condition_B", colnames(m)); stopifnot(length(A) == 3, length(B) == 3)
  m[m == 0] <- NA; m <- log2(m)
  ok <- rowSums(!is.na(m[, A])) >= 2 & rowSums(!is.na(m[, B])) >= 2 & !is.na(species)
  data.table(set = label, acc = acc, species = species, ok = ok, fc = rowMeans(m[, B], na.rm = TRUE) - rowMeans(m[, A], na.rm = TRUE),
             cells = rowSums(!is.na(m)))
}
summ <- function(t) t[ok == TRUE, .(n = .N, median = round(median(fc), 3), IQR = round(IQR(fc), 3),
                                    within_0.5 = round(mean(abs(fc - EXPECT[species]) <= 0.5), 3)), by = .(set, species)][order(set, match(species, names(EXPECT)))]
fp <- fread("swath_fragdia_combined_protein.tsv", sep = "\t")
fp_sp <- vapply(paste(fp$Protein, fp$`Indistinguishable Proteins`), sp1, "")
F_lfq <- fc_table(as.matrix(fp[, grep("MaxLFQ Intensity$", names(fp)), with = FALSE]), fp_sp, fp$`Protein ID`, "FragDIA MaxLFQ")
F_int <- fc_table(as.matrix(fp[, grep("_01 Intensity$", names(fp)), with = FALSE]), fp_sp, fp$`Protein ID`, "FragDIA Intensity")
dn <- function(f, label) { x <- fread(f, sep = "\t"); rc <- grep("Condition_", names(x), value = TRUE)
  fc_table(as.matrix(x[, rc, with = FALSE]), vapply(x$Protein.Names, sp1, ""), x$Protein.Group, label) }
D232 <- dn("../diann-hye/report.pg_matrix.tsv", "DIA-NN 2.3.2"); D270 <- dn("../diann-2.7-hye/report.pg_matrix.tsv", "DIA-NN 2.7.0")
cat(sprintf("FragDIA: %d protein groups, %d species-ambiguous; DIA-NN 2.3.2 %d, 2.7.0 %d\n", nrow(fp), sum(is.na(fp_sp)), nrow(D232), nrow(D270)))
print(summ(rbind(F_lfq, F_int, D232, D270)))
# Shared proteins: a FragDIA group matches a DIA-NN group when its Protein ID is one of the DIA-NN group's accessions; both scoreable.
key <- function(t) { t <- t[ok == TRUE]; t[, k := strsplit(acc, ";")]; t[, .(k = unlist(k)), by = .(acc, species, fc)] }
for (D in list(D232, D270)) {
  lab <- D$set[1]; d <- key(D); f <- F_lfq[ok == TRUE]
  j <- merge(f[, .(k = acc, species, fc_fp = fc)], d[, .(k, sp_d = species, fc_d = fc)], by = "k")
  j <- j[species == sp_d]; j <- j[!duplicated(k)]
  cat(sprintf("\nShared with %s: %d proteins\n", lab, nrow(j)))
  print(j[, .(n = .N, FragDIA_within = round(mean(abs(fc_fp - EXPECT[species]) <= 0.5), 3), DIANN_within = round(mean(abs(fc_d - EXPECT[species]) <= 0.5), 3),
              FragDIA_IQR = round(IQR(fc_fp), 3), DIANN_IQR = round(IQR(fc_d), 3)), by = species][order(match(species, names(EXPECT)))])
  only <- f[!acc %in% j$k]
  cat(sprintf("FragDIA-only (vs %s): %d\n", lab, nrow(only))); print(summ(only))
}
fwrite(summ(rbind(F_lfq, F_int, D232, D270)), "fragdia_scores.csv")
