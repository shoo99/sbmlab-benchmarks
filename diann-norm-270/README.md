# DIA-NN 2.7.0 normalization settings × PXD028735 HYE benchmark (2026-12-22 / 23)

Default (global + RT-dependent) vs `--no-rt-norm` (global only) vs `--no-norm` (none), on the six verified SWATH runs of [../diann-2.7-hye](../diann-2.7-hye).
Question: github.com/vdemichev/DiaNN/discussions/2091. Truth log2(B/A): human 0, yeast −1, E. coli +2.

- `run_norm.sh`: same command as the 2.7.0 run, reusing its first-pass .quant files (`--use-quant`); only the normalization option differs. 2 h 47 min each. Logs `*.log.txt`.
- **Not identical to the full run.** With first pass skipped, DIA-NN re-optimised the MS2 mass accuracy in the second pass (19 ppm; full run 14 ppm) and warned about it. All three settings used 19 ppm.
- `run_fixed.sh` (default_fixed14.*): default normalization, reused .quant, `--mass-acc 14 --mass-acc-ms1 10 --window 9` → protein matrix identical to the full run. `check_reuse.R` → `check_reuse.out`.
- `score_norm.R` → `score_norm.out`, `norm_scores.csv`, `fc_norm.csv`: same rules as the other HYE folders.
- `calls_norm.R` → `calls_norm.out`, `norm_calls.csv`: limma, 5% BH, proteins complete in 6 runs; also `--no-norm` followed by a per-run median or half-sample-mode shift.
- `rt_factor.py` → `rt_factor.out`: Precursor.Normalised / Precursor.Quantity by RT decile (needs report.parquet, not included: ~79 MB each).
- `chart_norm.py` → `diann-normalization.png`.

Post: https://sbmlab.com/blog/diann-no-norm-vs-no-rt-norm-normalization-known-ratio-benchmark-2026
