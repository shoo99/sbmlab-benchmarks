# Entrapment v2 (2026-11-23 to 11-27): rebuilt shuffled entrapment, three seeds, repeats, matched baselines

Why v2: a referee-style review of the first draft found that the v1 shuffled entrapment (`make_entrapment.py shuffle`)
shuffled every protein copy on its own, so a peptide shared by k target proteins got k different shuffled twins
(r = 1.04, not 1:1 as the paired estimator assumes), and that the entrapment headers kept the target's entry name and
gene, which DIA-NN uses for grouping. v2 changes only the databases and adds searches; engines, settings and raw files
(the verified downloads) are those of v1.

## Databases (`db/`)
- `s1`, `s2`, `s3`: shuffled entrapment built with FDRBench 1.1.1 (Wen et al. 2025), `-level protein -I2L -diann
  -uniprot -fix_nc c -check -fold 1 -seed 1|2|3`, by `../make_entrapment_fdrbench.py`. One twin per target peptide
  (target peptides with more than one twin: 0), r = 1.000 (0 missed cleavages, 7-30 aa) and 0.9998 with 1 or 2 missed
  cleavages. Targets are the original sequences (FDRBench writes them with I replaced by L; only its entrapment
  proteins are used). FDRBench 1.1.1 has no option to keep the protein N-terminal residue, so 7,195 of 31,695
  entrapment proteins start with M (targets: 31,615).
- `foreign`: the v1 Arabidopsis entrapment with unchanged sequences; entry names and genes now carry ENTRAP_ too
  (1,621 Arabidopsis gene symbols equal a target gene symbol).
- Every entrapment header: `sp|ENTRAP_<acc>|ENTRAP_<entry name> ... GN=ENTRAP_<gene>`.
- `entrapment_info_*.json`: counts, r for three digestion rules, twin checks; `md5_*.txt`: the FASTA files.

## Searches (`scripts/run_v2.sh`, `scripts/run_v2_target.sh`, `params/`)
- FragPipe 24.0: s1-s3, MBR on and off; s1 on and off again (repeat).
- MaxQuant 2.8.1: s1-s3, MBR on and off; s1 off again (repeat).
- DIA-NN 2.3.2, Orbitrap DIA and TripleTOF SWATH: new predicted library per database; s1-s3 and foreign with MBR on
  (`--reanalyse`). MBR off = `report-first-pass.parquet` of the same run (v1 used `--use-quant`). Orbitrap s1 MBR on
  again (repeat) and a fresh search without `--reanalyse` (`orbi_s1_mbr_off_fresh`).
- Target-only DIA-NN baselines with identical settings and a library from the target FASTA with the same flags
  (v1 baselines used the diann-hye library/settings). DDA baselines: the v1 target-only searches on verified raw files.
- `params/`: mqpar.xml (MBR on/off), FragPipe workflows, DIA-NN command lines (library, Orbitrap, SWATH, fresh MBR off).

## Results (`results/`)
`scripts/build_manifests.py` writes `searches_{s1,s2,s3,foreign,s1_repeat}.tsv`; `scripts/run_all.sh` runs
`extract.py` (Global and `--diann-q lib`), `score.py`, `paired.py` (Global and Lib) and `single_peptide.py` on each.
Files: `counts_*.csv`, `counts_lib_*.csv`, `scores_*.csv`, `paired_*.csv`/`.out`, `paired_lib_*.csv`,
`single_peptide_*.csv`/`.out`, `score_*.out`.

Checks that came out of v2:
- Repeats on identical input give identical counts at every reported level; there is no run-to-run variation at any
  reported level. MaxQuant (s1 MBR off): every data table (evidence, msms, msmsScans, peptides, proteinGroups, ...) is
  identical to the first run; only mqpar.xml (paths), parameters.txt (date), #runningTimes.txt and tables.pdf differ.
  FragPipe (s1 MBR on and off): ion.tsv, peptide.tsv, protein.tsv and all combined_*.tsv files are identical; psm.tsv
  differs in the Qvalue column only (323 to 4,639 rows per run, largest difference 1.9e-5), and MSBooster's spectraRT
  files differ. DIA-NN Orbitrap s1 MBR on gives identical counts at every level. Differences between runs here come from
  the input (entrapment seed), not from the engines. Details: results/extra/repeats.tsv.
- The DIA-NN first-pass report and the fresh MBR-off search give identical counts at every level.
- DIA-NN first-pass reports carry `Lib.Q.Value` and `Lib.PG.Q.Value` = 0 for every row (not computed). Counts with
  `--diann-q lib` are therefore meaningful for MBR-on reports only; the MBR-off rows of `counts_lib_*` and
  `paired_lib_*` are not used.
- MaxQuant per-run accounting now adds up (extract.py counts a transfer only where the run has no MS/MS row for that
  precursor): MBR off + transfers = MBR on in every seed.

## Script changes in v2 (repository-facing note; the manuscript keeps one sentence and points here)
- `extract.py`: a MaxQuant transfer is a (run, precursor) pair with a matched evidence row (type MULTI-MATCH; MaxQuant
  2.8.1 writes these with an empty `Type`, a `Match time difference` and no MS/MS) and no MS/MS row for that precursor
  in the same run. v1 also counted matched rows of precursors that had MS/MS in the run, so MBR off + transfers exceeded
  MBR on. FragPipe transfers (IonQuant match type MBR) are unchanged. IonQuant's match type `MBC` (ions quantified in a
  run without MS/MS there and not by MBR; present with MBR off too) is counted as a per-run identification, not as a
  transfer. A filter for MULTI-MATCH alone finds no transfers in MaxQuant 2.8.1 output.
- `extract.py --diann-q lib` and `paired.py --diann-q lib`: DIA-NN Lib.Q.Value / Lib.PG.Q.Value instead of Global.
- `single_peptide.py`: razor + unique counts (column `*_1pep_razor` = groups with at most one razor or unique peptide;
  for DIA-NN proteotypic peptides, which can be zero) and the two-peptide rule against a stricter cut on the engine's own
  protein ranking at the same number of target groups.
- `near_neighbours.py`: entrapment peptides one substitution from a target peptide.
- `results/extra/`: small intermediate files written from the search outputs by `prepare_extra_v2.py` (library sizes,
  per-run MBR lists with distinct precursors, DIA-NN protein-group filters, repeats, identified entrapment peptides,
  single-peptide counts with a razor + unique two-peptide rule), read by `extra_v2.py`.
