# FragPipe 25.0 (FragDIA) × PXD028735 HYE benchmark (2026-12-22)

FragPipe 25.0 (released 2026-12-16, academic Linux package: FragDIA 0.13.0, FragCast 0.11.1, MSFragger 4.5) on the same six SCIEX TripleTOF 6600+
SWATH runs and the same 31,695 target proteins scored with DIA-NN 2.3.2 in [../diann-hye](../diann-hye) and DIA-NN 2.7.0 in [../diann-2.7-hye](../diann-2.7-hye).
Raw files: the verified copies (md5 list in the DIA-NN folders). Truth log2(B/A): human 0, yeast −1, E. coli +2.

Licence: FragPipe 25 is downloaded from fragpipe.info after academic registration (University of Michigan Academic License; Thermo and Bruker reader
licences). The package is not redistributed here.

## Run
- `convert.sh`: .wiff → centroided mzML, ProteoWizard msconvert 3.0.25062 on Windows, `peakPicking vendor msLevel=1-`, two at a time. 1 h 43 min to 2 h 6 min per file (5 h 34 min wall), ~17 GB per mzML.
- FASTA: the DIA-NN FASTA (md5 in `source_fasta.md5`) plus reversed `rev_` decoys, no contaminants.
- `run_all.sh`: (1) `swath_predlib.workflow` = built-in `DIA-PredLib` plus a `database.db-path` line (the built-in file has none; headless FragPipe stops with "FASTA file path is empty" without it), manifest `swath.fp-manifest`, 24 threads, 50 GB. 1 h 52 min 39 s (library 14 min, FragDIA 1 h 32 min, FragDIA peak 24.2 GB). (2) `dda_lfqmbr.workflow` = built-in `LFQ-MBR` plus the FragPipe 24 database, the same six Orbitrap DDA mzML as the FragPipe 24 clean run, 12 min 45 s.
- `norm_variants.sh`: FragDIA again with `--normalization 0` and `1` (pass 1 read from the `.fd1` cache). `--intensity-mode ms1/ms2` reports were rewritten with `fragdia report-from-parquet`.
- Search spaces differ by default: FragPipe adds protein N-term acetylation and allows 3 variable mods; DIA-NN runs used M oxidation only, 1 variable mod.

## Score (same rules as DIA-NN/MaxQuant: ≥2 of 3 per condition, one species, mean log2, within ±0.5)
- `score_fragdia.R` → `score_fragdia.out`, `fragdia_scores.csv`: FragDIA MaxLFQ and Intensity vs DIA-NN 2.3.2/2.7.0, shared and FragDIA-only proteins.
- `score_variants.R` → `score_intensity_modes.out`, `score_normalization.out`.
- `ecoli_check.R` → `ecoli_check.out`: shared E. coli by intensity quartile in A; yeast and human medians.
- `export_fc.R` → `fc_three.csv`; `chart_fragdia.py` → `fragdia-vs-diann.png`.
- DDA: `Rscript ../fragpipe-hye/score_fragpipe.R <workdir> dda24|dda25` → `dda24/`, `dda25/`.

| SWATH, MaxLFQ | DIA-NN 2.3.2 | DIA-NN 2.7.0 | FragDIA |
|---|---|---|---|
| Scored human / yeast / E. coli | 5,456 / 2,322 / 434 | 5,469 / 2,466 / 571 | 5,605 / 2,522 / 518 |
| Within ±0.5 | 98.6 / 95.9 / 87.8% | 97.7 / 93.7 / 78.3% | 98.0 / 94.6 / 76.8% |
| Median yeast / E. coli | −1.064 / 2.066 | −1.092 / 2.006 | −1.128 / 2.300 |

Shared with 2.3.2 (7,958): FragDIA 99.0 / 96.0 / 81.9% vs DIA-NN 98.9 / 96.7 / 88.6%; shared E. coli median 2.315 vs 2.071, yeast −1.132 vs −1.065 (uncentred, fc_three.csv; ecoli_check.R centres each side on its human median and gives 2.303 vs 2.093). Precursor-level FragDIA ratios (combined_precursor.tsv) already show it: E. coli 2.309, yeast −1.122.
The shift is present at normalization 0, 1 and 3 and in every A-intensity quartile; MS2-only quantities stretch slightly more, MS1-only does not stretch but is noisy.
