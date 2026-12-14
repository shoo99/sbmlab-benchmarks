"""Re-analysis of the published per-aptamer summary statistics of Maretty et al. (Nat Med 2025): semaglutide 2.4 mg vs
placebo, SomaScan v4.1 (7,289 aptamers), serum at baseline and week 68, STEP 1 (no diabetes) and STEP 2 (type 2 diabetes).

Effect sizes are the authors' linear-regression coefficients for treatment on the change from baseline of log10 RFU
standardised by the baseline mean and s.d. (so 1.0 = one baseline s.d.); "adjusted" adds percent change and baseline of
body weight and HbA1c as covariates (the authors' "blocked" model). pvalue_adj = Holm, qvalue = Storey q (authors' code,
Zenodo 10.5281/zenodo.13356055). We cannot refit models: everything here is arithmetic on their table.

Questions:
 1. Reproduce the paper's counts (Holm and FDR) from the table.
 2. Replication: do STEP 1 hits move the same way in STEP 2?
 3. How much of each protein change is "explained" by the weight and HbA1c covariates (ratio adjusted / unadjusted)?
 4. Named proteins people ask about (appetite and fat hormones, pancreas, liver, inflammation, muscle, heart and kidney).
 5. Which proteins keep their change after adjustment in both trials?
Usage: python3 analyze.py > analyze.out   (reads step_summary.tsv.gz, writes results.json)
"""
import json
import numpy as np
import pandas as pd

d = pd.read_csv("step_summary.tsv.gz", sep="\t")
g = d.EntrezGeneSymbol.astype(str)
res = {"n_aptamers": int(len(d)), "n_unique_uniprot": int(d.UniProt.nunique())}
print(f"aptamers {len(d)}, unique UniProt entries {d.UniProt.nunique()}")

# 1. counts
print("\n== 1. aptamers changed (semaglutide vs placebo)")
res["counts"] = {}
for t, lab in (("s1", "STEP 1 unadjusted"), ("s2", "STEP 2 unadjusted"), ("s1adj", "STEP 1 adjusted for weight + HbA1c"),
               ("s2adj", "STEP 2 adjusted for weight + HbA1c")):
    holm = d[f"{t}_pvalue_adj"] < 0.05
    fdr = d[f"{t}_qvalue"] < 0.05
    up = fdr & (d[f"{t}_effect_size"] > 0)
    res["counts"][t] = {"holm": int(holm.sum()), "fdr": int(fdr.sum()), "fdr_up": int(up.sum()), "fdr_down": int((fdr & ~up).sum())}
    print(f"   {lab:38s} Holm<0.05 {holm.sum():5d}   q<0.05 {fdr.sum():5d} (up {up.sum()}, down {(fdr & ~up).sum()})")

# 2. replication STEP 1 -> STEP 2
s1hit = d.s1_qvalue < 0.05
same = np.sign(d.s1_effect_size) == np.sign(d.s2_effect_size)
rho = d[["s1_effect_size", "s2_effect_size"]].corr(method="spearman").iloc[0, 1]
rho_hit = d.loc[s1hit, ["s1_effect_size", "s2_effect_size"]].corr(method="spearman").iloc[0, 1]
res["replication"] = {"s1_fdr_hits": int(s1hit.sum()), "same_sign_in_s2": round(float(same[s1hit].mean()), 4),
                      "also_fdr_in_s2_same_sign": round(float((same & (d.s2_qvalue < 0.05))[s1hit].mean()), 4),
                      "spearman_all": round(float(rho), 3), "spearman_s1_hits": round(float(rho_hit), 3)}
print("\n== 2. replication: STEP 1 q<0.05 aptamers in STEP 2")
print(f"   {s1hit.sum()} hits; same direction in STEP 2 {100 * same[s1hit].mean():.1f}%; also q<0.05 there "
      f"{100 * res['replication']['also_fdr_in_s2_same_sign']:.1f}%; Spearman of effects: all {rho:.2f}, hits {rho_hit:.2f}")

# 3. attenuation by the weight + HbA1c covariates, STEP 1 hits
print("\n== 3. STEP 1 q<0.05 aptamers: adjusted effect / unadjusted effect")
r = (d.s1adj_effect_size / d.s1_effect_size)[s1hit]
cats = {"sign flips (< 0)": r < 0, "0 to < 0.5 (mostly gone)": (r >= 0) & (r < 0.5), "0.5 to < 0.8": (r >= 0.5) & (r < 0.8),
        ">= 0.8 (mostly kept)": r >= 0.8}
res["attenuation_s1"] = {"n": int(len(r)), "median_ratio": round(float(r.median()), 3),
                         "share": {k: round(float(v.mean()), 4) for k, v in cats.items()}}
adj_abs = d.s1adj_effect_size[s1hit].abs()
sig_flip = s1hit & (d.s1adj_effect_size / d.s1_effect_size < 0) & (d.s1adj_qvalue < 0.05)
res["attenuation_s1"].update({"median_abs_adjusted_effect": round(float(adj_abs.median()), 3),
                              "median_abs_unadjusted_effect": round(float(d.s1_effect_size[s1hit].abs().median()), 3),
                              "n_kept_80": int((r >= 0.8).sum()), "n_sign_flip_q05_after_adjustment": int(sig_flip.sum()),
                              "sign_flip_q05_genes": sorted(set(d.EntrezGeneSymbol[sig_flip].astype(str)))})
print(f"   n {len(r)}, median ratio {r.median():.2f}; median |effect| unadjusted {d.s1_effect_size[s1hit].abs().median():.3f}, "
      f"adjusted {adj_abs.median():.3f}; kept >= 0.8: {(r >= 0.8).sum()} aptamers")
print(f"   sign flipped AND q < 0.05 after adjustment: {sig_flip.sum()} aptamers: {', '.join(sorted(set(d.EntrezGeneSymbol[sig_flip].astype(str))))}")
for k, v in cats.items():
    print(f"   {k:28s} {100 * v.mean():5.1f}%")

# 4. named proteins: for genes with several aptamers, the aptamer with the smallest STEP 1 unadjusted p is shown, except
#    where that aptamer's target is a different molecule (GHRL: the smallest-p aptamer targets obestatin, so ghrelin's own
#    aptamer seq.8447.11 is used)
OVERRIDE = {"GHRL": "seq.8447.11"}
PANEL = [("appetite / fat", ["LEP", "ADIPOQ", "GHRL", "INS", "GDF15"]),
         ("exocrine pancreas", ["PRSS1", "PNLIP", "CPA1", "CELA2A", "AMY2A"]),
         ("liver / metabolism", ["SHBG", "IGFBP1", "IGFBP2", "GPT", "PCSK9"]),
         ("inflammation", ["CRP", "SAA1", "IL6"]),
         ("muscle", ["MSTN", "FST", "CKM", "MB"]),
         ("heart / kidney", ["NPPB", "CST3", "B2M"])]
print("\n== 4. named proteins (effect in baseline s.d.; q value) STEP 1 | STEP 1 adjusted | STEP 2 | STEP 2 adjusted")
res["panel"] = []
for cat, genes in PANEL:
    print(f"   -- {cat}")
    for gene in genes:
        x = d[g == gene]
        if x.empty:
            print(f"   {gene:7s} not on the panel"); continue
        row = x[x.ANALYTEID == OVERRIDE[gene]].iloc[0] if gene in OVERRIDE else x.loc[x.s1_pvalue.idxmin()]
        rec = {"category": cat, "gene": gene, "aptamer": row.ANALYTEID, "n_aptamers": int(len(x)), "target": row.TargetFullName}
        cells = []
        for t in ("s1", "s1adj", "s2", "s2adj"):
            rec[f"{t}_effect"] = round(float(row[f"{t}_effect_size"]), 3); rec[f"{t}_q"] = float(f"{row[f'{t}_qvalue']:.3g}")
            cells.append(f"{row[f'{t}_effect_size']:+.2f} ({row[f'{t}_qvalue']:.1e})")
        res["panel"].append(rec)
        print(f"   {gene:7s} " + " | ".join(cells) + f"   [{len(x)} aptamer(s)]")

# 5. kept after adjustment in both trials (q < 0.05 in both adjusted models, same direction)
both = (d.s1adj_qvalue < 0.05) & (d.s2adj_qvalue < 0.05) & (np.sign(d.s1adj_effect_size) == np.sign(d.s2adj_effect_size))
k = d[both].sort_values("s1adj_pvalue")
res["kept_both_adjusted"] = [{"gene": r.EntrezGeneSymbol, "aptamer": r.ANALYTEID, "target": r.TargetFullName,
                              "s1adj_effect": round(float(r.s1adj_effect_size), 3), "s2adj_effect": round(float(r.s2adj_effect_size), 3),
                              "s1_effect": round(float(r.s1_effect_size), 3)} for r in k.itertuples()]
print(f"\n== 5. q<0.05 after adjustment in BOTH trials, same direction: {len(k)} aptamers")
for r in k.itertuples():
    print(f"   {str(r.EntrezGeneSymbol):10s} {r.s1adj_effect_size:+.2f} / {r.s2adj_effect_size:+.2f}  (unadjusted STEP 1 {r.s1_effect_size:+.2f})  {r.TargetFullName}")

json.dump(res, open("results.json", "w"), ensure_ascii=False, indent=1)
