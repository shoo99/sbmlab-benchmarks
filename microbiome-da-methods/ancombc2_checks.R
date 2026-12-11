## ANCOM-BC2 follow-up checks for the post (2026-12-11), on the same simulated data sets as da_study.R:
##  1. package defaults (Holm, prv_cut = 0.10) vs the study settings (BH, prv_cut = 0), null and planted scenarios;
##  2. null scenario, study settings: how sparse the OTUs that ANCOM-BC2 calls are.
## Usage: OPENBLAS_NUM_THREADS=1 ./env/bin/Rscript ancombc2_checks.R > ancombc2_checks.out   (~25 min on 4 cores)
suppressPackageStartupMessages({ library(MicrobiomeStat); library(ANCOMBC); library(parallel) })
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "..", "common", "known_ratio.R"))
REPS <- 20; N_PER_GROUP <- 20; N_CHANGED <- 15; FOLD <- 4; BLOOM <- 8; MIN_PRESENT <- 4; ELIGIBLE_PREV <- 0.50
quiet <- function(expr) { out <- NULL; invisible(utils::capture.output(out <- suppressWarnings(suppressMessages(expr)))); out }
## ---- template
data(smokers)
meta0 <- smokers$meta
otu <- smokers$otu[, meta0$AIRWAYSITE == "Throat" & meta0$SIDEOFBODY == "Left"]
otu <- otu[, colSums(otu) >= 1000]
otu <- otu[rowMeans(otu > 0) >= 0.10, ]
rownames(otu) <- paste0("otu", seq_len(nrow(otu)))
eligible <- rownames(otu)[rowMeans(otu > 0) >= ELIGIBLE_PREV]
bloom_otu <- rownames(otu)[which.max(rowSums(otu))]
eligible <- setdiff(eligible, bloom_otu)

## ---- one data set with a known answer
simulate <- function(scenario, rep) {
  set.seed(1000 * match(scenario, c("null", "planted", "bloom")) + rep)
  cnt <- otu[, sample(ncol(otu), 2 * N_PER_GROUP)]
  grp <- factor(rep(c("A", "B"), each = N_PER_GROUP))
  truth <- setNames(rep(0, nrow(cnt)), rownames(cnt))
  if (scenario != "null") {
    ch <- sample(eligible, N_CHANGED)
    truth[ch] <- sample(c(-1, 1), N_CHANGED, TRUE) * log2(FOLD)
  }
  if (scenario == "bloom") truth[bloom_otu] <- log2(BLOOM)
  abs_b <- cnt[, grp == "B"] * 2^truth                                   # absolute change in group B
  mod <- cbind(cnt[, grp == "A"], abs_b)
  depth <- colSums(cnt)
  out <- sapply(seq_len(ncol(mod)), function(j) rmultinom(1, depth[j], mod[, j] / sum(mod[, j])))
  dimnames(out) <- dimnames(cnt)
  keep <- rowSums(out > 0) >= MIN_PRESENT
  list(cnt = out[keep, ], grp = grp, truth = truth[keep])
}

one <- function(scenario, i, defaults) {
  d <- simulate(scenario, i)
  meta <- data.frame(group = d$grp, sample_id = colnames(d$cnt), row.names = colnames(d$cnt))
  b <- if (defaults) quiet(ancombc2(data = d$cnt, taxa_are_rows = TRUE, meta_data = meta, fix_formula = "group", verbose = FALSE, n_cl = 1))$res
       else quiet(ancombc2(data = d$cnt, taxa_are_rows = TRUE, meta_data = meta, fix_formula = "group", p_adj_method = "BH",
                           prv_cut = 0, lib_cut = 0, struc_zero = FALSE, neg_lb = FALSE, alpha = 0.05, verbose = FALSE, n_cl = 1))$res
  tr <- d$truth[b$taxon]
  out <- c()
  for (col in c("diff_groupB", "diff_robust_groupB")) {
    call <- b[[col]] %in% TRUE
    o <- call_outcome(call, b$lfc_groupB, b$taxon, d$truth); s <- call_summary(o)
    ch <- sum(tr != 0)
    out <- c(out, setNames(c(s$calls, s$false + s$wrong_direction, if (ch) s$right / ch else NA, s$fdp), paste(col, c("calls","false","power","fdp"))))
  }
  c(p05 = mean(b$p_groupB[tr == 0] < 0.05, na.rm = TRUE), tested = nrow(b), out)
}
for (defaults in c(TRUE, FALSE)) for (scenario in c("null", "planted")) {
  res <- mclapply(seq_len(REPS), function(i) one(scenario, i, defaults), mc.cores = 4)
  m <- do.call(rbind, res)
  cat(sprintf("\n== ANCOM-BC2 %s, %s\n", if (defaults) "package defaults (holm, prv_cut 0.10)" else "study settings (BH, prv_cut 0)", scenario))
  print(round(colMeans(m, na.rm = TRUE), 3))
  if (scenario == "null") cat("reps with any raw call:", sum(m[, "diff_groupB calls"] > 0), "of", REPS, "\n")
}
## null scenario, study settings: how many samples are non-zero for ANCOM-BC2's (false) calls vs all tested OTUs
res <- mclapply(1:20, function(i) {
  d <- simulate("null", i)
  meta <- data.frame(group = d$grp, sample_id = colnames(d$cnt), row.names = colnames(d$cnt))
  b <- quiet(ancombc2(data = d$cnt, taxa_are_rows = TRUE, meta_data = meta, fix_formula = "group", p_adj_method = "BH",
                      prv_cut = 0, lib_cut = 0, struc_zero = FALSE, neg_lb = FALSE, alpha = 0.05, verbose = FALSE, n_cl = 1))$res
  nz <- rowSums(d$cnt[b$taxon, ] > 0)
  call <- b$diff_groupB %in% TRUE
  data.frame(rep = i, taxon = b$taxon, nz = nz, call = call, lfc = b$lfc_groupB, se = b$se_groupB)
}, mc.cores = 4)
x <- do.call(rbind, res)
cat("calls per rep:", round(sum(x$call) / 20, 2), "\n")
cat("non-zero samples (of 40), called OTUs: median", median(x$nz[x$call]), " quartiles", quantile(x$nz[x$call], c(.25,.75)), "\n")
cat("non-zero samples (of 40), all tested OTUs: median", median(x$nz), " quartiles", quantile(x$nz, c(.25,.75)), "\n")
cat("share of calls among OTUs in <= 8 samples:", round(mean(x$call[x$nz <= 8]), 3), " vs > 20 samples:", round(mean(x$call[x$nz > 20]), 3), "\n")
cat("calls with nz <= 8:", sum(x$call & x$nz <= 8), "of", sum(x$call), "\n")
cat("\nANCOMBC", format(packageVersion("ANCOMBC")), "| R", R.version$major, R.version$minor, "\n")
