## Same rules as ../diann-hye/score_diann.R: >=2 of 3 valid per condition, difference of mean log2, within +/-0.5 of truth, one species.
suppressPackageStartupMessages(library(data.table))
EXPECT <- c(Human = 0, Yeast = -1, Ecoli = 2)
FILES <- c(full_v270 = "../diann-2.7-hye/report.pg_matrix.tsv", default = "default.pg_matrix.tsv",
           no_rt_norm = "no_rt_norm.pg_matrix.tsv", no_norm = "no_norm.pg_matrix.tsv")
sp_of <- function(n) { s <- unique(regmatches(n, gregexpr("_(HUMAN|YEAST|ECOLI)\\b", n))[[1]])
  s <- c(`_HUMAN` = "Human", `_YEAST` = "Yeast", `_ECOLI` = "Ecoli")[s]; if (length(s) == 1) s else NA_character_ }
read1 <- function(f) {
  x <- fread(f, sep = "\t"); rc <- grep("Condition_", names(x), value = TRUE)
  A <- sort(grep("Condition_A", rc, value = TRUE)); B <- sort(grep("Condition_B", rc, value = TRUE))
  stopifnot(length(A) == 3, length(B) == 3)
  m <- as.matrix(x[, c(A, B), with = FALSE]); m[m == 0] <- NA; m <- log2(m)
  colnames(m) <- c("A1", "A2", "A3", "B1", "B2", "B3")
  sdna <- function(z) apply(z, 1, sd, na.rm = TRUE)
  data.table(pg = x$Protein.Group, species = vapply(x$Protein.Names, sp_of, ""), m,
             ok = rowSums(!is.na(m[, 1:3])) >= 2 & rowSums(!is.na(m[, 4:6])) >= 2,
             fc = rowMeans(m[, 4:6], na.rm = TRUE) - rowMeans(m[, 1:3], na.rm = TRUE),
             sdA = sdna(m[, 1:3]), sdB = sdna(m[, 4:6]), intA = rowMeans(m[, 1:3], na.rm = TRUE)) }
L <- lapply(FILES, read1)
summ <- function(d, lab) { hm <- median(d[species == "Human", fc])
  rbindlist(lapply(names(EXPECT), function(s) { q <- d[species == s]; e <- EXPECT[[s]]
    data.table(set = lab, species = s, n = nrow(q), median = round(median(q$fc), 3), IQR = round(IQR(q$fc), 3),
      within = round(100 * mean(abs(q$fc - e) <= .5), 1), within_centred = round(100 * mean(abs(q$fc - hm - e) <= .5), 1),
      sdA = round(median(q$sdA, na.rm = TRUE), 3), sdB = round(median(q$sdB, na.rm = TRUE), 3)) })) }
cat("== rows in each matrix\n"); print(sapply(L, nrow))
res <- rbindlist(lapply(names(L), function(k) summ(L[[k]][ok == TRUE], k)))
cat("\n== all scored proteins\n"); print(res); fwrite(res, "norm_scores.csv")
common <- Reduce(intersect, lapply(L, function(d) d[ok == TRUE, pg]))
cat("\n== proteins scored in all four:", length(common), "\n")
print(rbindlist(lapply(names(L), function(k) summ(L[[k]][pg %in% common], k))))
cat("\n== full run vs --use-quant default\n")
j <- merge(L$full_v270[ok == TRUE], L$default[ok == TRUE], by = "pg")
cat("shared", nrow(j), " max |dfc|", max(abs(j$fc.x - j$fc.y)), " median |dfc|", median(abs(j$fc.x - j$fc.y)), "\n")
cat("\n== per-run median log2 of human proteins complete in all 6, relative to run A1\n")
hs <- Reduce(intersect, lapply(L, function(d) d[species == "Human" & complete.cases(d[, .(A1, A2, A3, B1, B2, B3)]), pg]))
print(rbindlist(lapply(names(L), function(k) { v <- L[[k]][pg %in% hs][, lapply(.SD, median), .SDcols = c("A1","A2","A3","B1","B2","B3")]
  cbind(set = k, n = length(hs), round(v - v$A1, 3)) })))
cat("\n== limma-style check: Welch t, BH, same proteins (complete in 6), human called at q<0.05, no fold filter\n")
al <- Reduce(intersect, lapply(L, function(d) d[complete.cases(d[, .(A1, A2, A3, B1, B2, B3)]), pg]))
print(rbindlist(lapply(names(L), function(k) { d <- L[[k]][match(al, pg)]; M <- as.matrix(d[, .(A1, A2, A3, B1, B2, B3)])
  a <- M[, 1:3]; b <- M[, 4:6]; se2 <- function(z) apply(z, 1, var) / 3; va <- se2(a); vb <- se2(b)
  t <- (rowMeans(b) - rowMeans(a)) / sqrt(va + vb); df <- (va + vb)^2 / (va^2 / 2 + vb^2 / 2)
  q <- p.adjust(2 * pt(-abs(t), df), "BH")
  data.table(set = k, n = length(al), human = d[, sum(species == "Human")], human_called = sum(q < .05 & d$species == "Human"),
    yeast_called_pct = round(100 * mean(q[d$species == "Yeast"] < .05), 1), ecoli_called_pct = round(100 * mean(q[d$species == "Ecoli"] < .05), 1)) })))
cat("\n== change against default, shared scored proteins\n")
for (k in c("no_rt_norm", "no_norm")) { j <- merge(L$default[ok == TRUE], L[[k]][ok == TRUE], by = c("pg", "species"))
  print(j[, .(set = k, n = .N, median_shift = round(median(fc.y - fc.x), 3), p95_abs = round(quantile(abs(fc.y - fc.x), .95), 3)), by = species]) }
fwrite(rbindlist(lapply(names(L)[-1], function(k) cbind(set = k, L[[k]][ok == TRUE, .(pg, species, fc = round(fc, 4), intA = round(intA, 3))]))), "fc_norm.csv")
