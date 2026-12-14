# Semaglutide and the serum proteome: re-analysing the STEP 1/2 summary statistics (2026-12-14)

Post: [What Wegovy changes in blood beyond weight](https://sbmlab.com/blog/semaglutide-wegovy-blood-proteome-step-trials-reanalysis-2026) ([한국어](https://sbmlab.com/blog/semaglutide-wegovy-blood-proteome-step-trials-reanalysis-2026-ko)).

What does semaglutide 2.4 mg (Wegovy) change in blood beyond weight? Maretty et al. (*Nat Med* 2025, doi:10.1038/s41591-024-03355-2, open access, CC BY 4.0) measured 7,289 SomaScan v4.1 aptamers in serum at baseline and week 68 in STEP 1 (no diabetes, n = 1,133 analysed) and STEP 2 (type 2 diabetes, n = 395 in the 2.4 mg vs placebo comparison). Sample-level data are available from Novo Nordisk only on application, but the paper publishes per-aptamer effects, standard errors, Holm-adjusted p values and q values for every aptamer, with and without adjustment for weight and HbA1c change. This folder re-reads that table; it cannot refit any model.

- **Reproduced.** Holm < 0.05: 495 aptamers in STEP 1, 277 in STEP 2; q < 0.05: 1,718 and 1,025. After adjustment for weight and HbA1c: 47 and 15 (Holm), 153 and 21 (q). All as in the paper.
- **Most changes go with weight and HbA1c.** For the 1,718 STEP 1 aptamers with q < 0.05, the adjusted effect is a median 16% of the unadjusted one; for 74% it is under half; the median absolute effect drops from 0.163 to 0.060 s.d. 36% end up on the other side of zero, most of them close to it, but 17 of those flips are q < 0.05 after adjustment (adiponectin, IGFBP1, LEPR and others). 210 aptamers (12%) keep at least 80%.
- **What stays in both trials is mostly the exocrine pancreas.** 16 aptamers have q < 0.05 after adjustment in both STEP 1 and STEP 2, in the same direction; 12 of them are digestive enzymes from the exocrine pancreas (trypsin 1/2/3, chymotrypsinogen B1/B2, carboxypeptidase A1 and B (two aptamers), pancreatic lipase, inactive lipase-related protein 1, lipase-related protein 2, elastase 2A) and one is colipase. The authors already report that the top upregulated proteins, including in the weight-adjusted analysis, are exocrine pancreas digestive enzymes (Extended Data Fig. 3 and Discussion); this folder adds the two-trial overlap list. The US Wegovy label reports mean increases of amylase (15-16%) and lipase (39%) not seen with placebo.
- **Appetite, fat, inflammation and liver markers mostly line up with weight.** Leptin (-0.70 s.d.), ghrelin (+0.39, its own aptamer seq.8447.11, not the obestatin one), CRP (-0.65), SHBG (+0.49) and IGFBP2 (+0.78) change in STEP 1 and are close to zero after adjustment; adiponectin (+0.38) turns slightly negative (-0.18, q = 0.004).
- **Muscle-related proteins barely move.** Myostatin -0.11, creatine kinase M -0.13, myoglobin -0.19 s.d. in STEP 1 (none in STEP 2), all near zero after adjustment. Serum levels say nothing about muscle mass itself.
- **Replication.** Of the 1,718 STEP 1 hits, 82.9% move the same way in STEP 2 and 40.1% are also q < 0.05 there (STEP 2 is smaller); Spearman of effects 0.78 among those hits.

## Data and units

`download.sh` fetches the Supplementary Data (`41591_2024_3355_MOESM3_ESM.xlsx`, md5 `0b871e4de4a1c1eddfdddb62568565bd`). `extract.py` copies the four treatment sheets (S2, S3: unadjusted; S6, S7: adjusted) into `step_summary.tsv.gz` (7,289 rows, tracked) and Supplementary Table 1 into `clinical_summary.tsv`. Per the paper and its code (Zenodo 10.5281/zenodo.13356055, `utils.R`, `an02_tx.R`): each aptamer was log10-transformed and standardised with the mean and s.d. of that trial's baseline samples; the effect is the linear-regression coefficient for semaglutide 2.4 mg vs placebo on the change from baseline to week 68, with the baseline value as covariate (`CHG ~ TRT01P + BASE`). The adjusted model adds percent change and baseline of body weight and HbA1c. So an effect of 1.0 is one baseline s.d. of log10 RFU. `pvalue_adj` is Holm and `qvalue` is Storey's q, both within trial.

## Caveats

- Summary statistics only: no refitting, no other covariates, no per-person data.
- Adjusting for weight change that happened after randomisation is not a causal split into "via weight" and "not via weight"; it is how much of the treatment effect lines up with weight and HbA1c change.
- SomaScan aptamers can bind more than the named protein; 6,402 unique UniProt entries for 7,289 aptamers. For named proteins with several aptamers, `analyze.py` shows the one with the smallest STEP 1 unadjusted p.
- 11 of the 14 authors are or were Novo Nordisk employees (competing interests in the paper).
- On-treatment population: people not on treatment at week 68 were excluded (paper Methods), so this is not intention-to-treat.
- Weight change differs sharply between arms, so the adjusted effect is partly an extrapolation to equal weight change; adjusting for a post-randomisation variable can also push effects across zero.

## Run

```bash
bash download.sh && python3 extract.py     # needs pandas + openpyxl; only to rebuild step_summary.tsv.gz
python3 analyze.py > analyze.out            # pandas + numpy; writes results.json
python3 figure.py                           # matplotlib; semaglutide_step_proteome.png
```

![STEP 1 unadjusted vs adjusted effects, and named proteins](semaglutide_step_proteome.png)
