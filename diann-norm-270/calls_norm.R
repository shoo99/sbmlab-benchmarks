## limma on the three settings (same .quant files, same settings otherwise), proteins complete in all 6 runs in all three.
## + no_norm followed by a median shift per run in R, to see whether normalising afterwards gets back to the built-in result.
suppressPackageStartupMessages({library(data.table); library(limma)})
sp_of <- function(n) { s <- unique(regmatches(n, gregexpr("_(HUMAN|YEAST|ECOLI)\\b", n))[[1]])
  s <- c(`_HUMAN` = "Human", `_YEAST` = "Yeast", `_ECOLI` = "Ecoli")[s]; if (length(s) == 1) s else NA_character_ }
rd <- function(f) { x <- fread(f, sep = "\t"); rc <- grep("Condition_", names(x), value = TRUE)
  cc <- c(sort(grep("Condition_A", rc, value = TRUE)), sort(grep("Condition_B", rc, value = TRUE))); stopifnot(length(cc) == 6)
  m <- as.matrix(x[, cc, with = FALSE]); m[m == 0] <- NA; m <- log2(m); dimnames(m) <- list(x$Protein.Group, c("A1","A2","A3","B1","B2","B3"))
  list(m = m, sp = setNames(vapply(x$Protein.Names, sp_of, ""), x$Protein.Group)) }
K <- c("default", "no_rt_norm", "no_norm"); L <- lapply(setNames(paste0(K, ".pg_matrix.tsv"), K), rd)
keep <- Reduce(intersect, lapply(L, function(l) rownames(l$m)[rowSums(is.na(l$m)) == 0])); sp <- L[[1]]$sp[keep]
M <- lapply(L, function(l) l$m[keep, ])
med <- apply(M$no_norm, 2, median); M$no_norm_then_median <- sweep(M$no_norm, 2, med - mean(med))
## Half-sample mode (Robertson & Cryer 1974), the estimator DIA-NN's README suggests for checking normalisation: per run, mode of log2(run / protein mean).
hsm <- function(x) { x <- sort(x); while (length(x) > 3) { h <- ceiling(length(x) / 2); w <- x[h:length(x)] - x[1:(length(x) - h + 1)]; i <- which.min(w); x <- x[i:(i + h - 1)] }
  if (length(x) == 3) { d <- diff(x); x <- if (d[1] < d[2]) x[1:2] else if (d[1] > d[2]) x[2:3] else x[2] }; mean(x) }
pm <- apply(M$no_norm - rowMeans(M$no_norm), 2, median); M$no_norm_then_centred_median <- sweep(M$no_norm, 2, pm - mean(pm))
mo <- apply(M$no_norm - rowMeans(M$no_norm), 2, hsm); M$no_norm_then_mode <- sweep(M$no_norm, 2, mo - mean(mo))
E <- c(Human = 0, Yeast = -1, Ecoli = 2); des <- cbind(1, rep(0:1, each = 3))
cat("proteins complete in 6 runs in all three:", length(keep), "\n"); print(table(sp))
out <- rbindlist(lapply(names(M), function(k) { m <- M[[k]]; f <- eBayes(lmFit(m, des)); q <- p.adjust(f$p.value[, 2], "BH"); fc <- f$coefficients[, 2]
  hit <- q < .05; hf <- hit & abs(fc) > log2(1.5); rng <- diff(range(apply(m[sp == "Human", ], 2, median)))
  cv <- function(z) 100 * apply(2^z, 1, function(v) sd(v) / mean(v)); cvs <- pmax(0, (cv(m[, 1:3]) + cv(m[, 4:6])) / 2)
  data.table(set = k, human_run_range = round(rng, 3), median_cv = round(median(cvs), 1),
    med_H = round(median(fc[sp == "Human"]), 3), med_Y = round(median(fc[sp == "Yeast"]), 3), med_E = round(median(fc[sp == "Ecoli"]), 3),
    wH = round(100*mean(abs(fc[sp == "Human"]) <= .5), 1), wY = round(100*mean(abs(fc[sp == "Yeast"] + 1) <= .5), 1), wE = round(100*mean(abs(fc[sp == "Ecoli"] - 2) <= .5), 1),
    H_called = sum(hit & sp == "Human"), Y_called = sum(hit & sp == "Yeast"), E_called = sum(hit & sp == "Ecoli"),
    FDP = round(100 * sum(hit & sp == "Human") / sum(hit), 1),
    H_fc1.1 = sum(hit & abs(fc) > log2(1.1) & sp == "Human"), H_fc1.2 = sum(hit & abs(fc) > log2(1.2) & sp == "Human"), H_fc = sum(hf & sp == "Human"), Y_fc = sum(hf & sp == "Yeast"), E_fc = sum(hf & sp == "Ecoli"), FDP_fc = round(100 * sum(hf & sp == "Human") / sum(hf), 2)) }))
print(t(out)); fwrite(out, "norm_calls.csv")
cat("\nhuman per-run medians relative to their mean\n"); print(round(t(sapply(M, function(m) { v <- apply(m[sp == "Human", ], 2, median); v - mean(v) })), 3))
cat("\npooled log2(B/A) of all proteins: median and half-sample mode (README check: both should be near 0)\n")
print(round(t(sapply(M, function(m) { f <- rowMeans(m[, 4:6]) - rowMeans(m[, 1:3]); c(median = median(f), mode = hsm(f)) })), 3))
cat("\nper-run shift applied by the raw-intensity median, B minus A:", round(mean((med - mean(med))[1:3]) - mean((med - mean(med))[4:6]), 3), "\n")
