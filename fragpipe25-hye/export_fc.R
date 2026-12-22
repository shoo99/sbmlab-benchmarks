## log2(B/A) of every scoreable protein for FragDIA (MaxLFQ), DIA-NN 2.3.2 and 2.7.0, same rules as score_fragdia.R, plus whether
## FragDIA and DIA-NN 2.3.2 both quantify it (shared: the FragDIA Protein ID is one of the DIA-NN group's accessions). -> fc_three.csv
suppressPackageStartupMessages(library(data.table))
sp1 <- function(s) { s <- unique(regmatches(s, gregexpr("_(HUMAN|YEAST|ECOLI)\\b", s))[[1]]); s <- c(`_HUMAN`="Human",`_YEAST`="Yeast",`_ECOLI`="Ecoli")[s]; if (length(s) == 1) unname(s) else NA_character_ }
fc <- function(m, sp, acc, tool) { A <- grep("Condition_A", colnames(m)); B <- grep("Condition_B", colnames(m)); m[m == 0] <- NA; m <- log2(m)
  ok <- rowSums(!is.na(m[, A])) >= 2 & rowSums(!is.na(m[, B])) >= 2 & !is.na(sp)
  data.table(tool = tool, acc = acc, species = sp, fc = rowMeans(m[, B], na.rm = TRUE) - rowMeans(m[, A], na.rm = TRUE))[ok] }
fp <- fread("swath_fragdia_combined_protein.tsv")
F <- fc(as.matrix(fp[, grep("MaxLFQ Intensity$", names(fp)), with = FALSE]), vapply(paste(fp$Protein, fp$`Indistinguishable Proteins`), sp1, ""), fp$`Protein ID`, "FragDIA (FragPipe 25.0)")
dn <- function(f, tool) { x <- fread(f); fc(as.matrix(x[, grep("Condition_", names(x)), with = FALSE]), vapply(x$Protein.Names, sp1, ""), x$Protein.Group, tool) }
D2 <- dn("../diann-hye/report.pg_matrix.tsv", "DIA-NN 2.3.2"); D7 <- dn("../diann-2.7-hye/report.pg_matrix.tsv", "DIA-NN 2.7.0")
shared <- intersect(F$acc, unlist(strsplit(D2$acc, ";")))
F[, shared_with_232 := acc %in% shared]
D2[, shared_with_232 := vapply(strsplit(acc, ";"), function(a) any(a %in% shared), TRUE)]; D7[, shared_with_232 := NA]
fwrite(rbind(F, D2, D7), "fc_three.csv"); cat(nrow(F), nrow(D2), nrow(D7), length(shared), "\n")
