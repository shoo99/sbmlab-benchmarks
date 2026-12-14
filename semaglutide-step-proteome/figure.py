"""Figure for the semaglutide STEP proteome re-analysis, drawn from step_summary.tsv.gz.
Usage: python3 figure.py   -> semaglutide_step_proteome.png next to this script (needs pandas + matplotlib)
  a  STEP 1: unadjusted effect vs effect adjusted for weight and HbA1c, every aptamer; exocrine pancreas enzymes highlighted
  b  named proteins: unadjusted and adjusted effect in STEP 1 and STEP 2
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
PANC = {"PRSS1", "PRSS2", "PRSS3", "PNLIP", "PNLIPRP1", "PNLIPRP2", "CPA1", "CPA2", "CPB1", "CTRB1", "CTRB2", "CELA2A",
        "CELA3A", "CELA3B", "CLPS", "AMY2A", "AMY2B", "CTRC"}
SHOW = ["CPA1", "PNLIP", "PRSS1", "AMY2A", "LEP", "GHRL", "ADIPOQ", "CRP", "SHBG", "IGFBP2", "NPPB", "MSTN", "CKM", "MB"]
d = pd.read_csv(HERE / "step_summary.tsv.gz", sep="\t")
g = d.EntrezGeneSymbol.astype(str)

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.4), gridspec_kw={"width_ratios": [1, 1.25]})
hit = d.s1_qvalue < 0.05
a.scatter(d.s1_effect_size[~hit], d.s1adj_effect_size[~hit], s=3, color=GRID, label="not changed (q >= 0.05)")
a.scatter(d.s1_effect_size[hit], d.s1adj_effect_size[hit], s=4, color=MUTED, label="changed, STEP 1 (q < 0.05)")
p = g.isin(PANC)
a.scatter(d.s1_effect_size[p], d.s1adj_effect_size[p], s=16, color="#eb6834", label="exocrine pancreas enzymes")
lim = [-1.7, 1.7]
a.plot(lim, lim, color=INK, lw=0.7, ls="--"); a.axhline(0, color=INK, lw=0.5); a.axvline(0, color=INK, lw=0.5)
a.set_xlim(lim); a.set_ylim(lim)
a.set_xlabel("unadjusted effect (baseline s.d.)", fontsize=9); a.set_ylabel("adjusted for weight and HbA1c", fontsize=9)
a.set_title("a  STEP 1, 7,289 aptamers: most changes shrink toward 0 after adjustment", fontsize=9, loc="left")
a.legend(fontsize=7, frameon=False, loc="upper left")

rows = []
for gene in SHOW:
    x = d[g == gene]
    pick = x[x.ANALYTEID == "seq.8447.11"].iloc[0] if gene == "GHRL" else x.loc[x.s1_pvalue.idxmin()]   # same rule as analyze.py
    rows.append((gene, pick))
y = range(len(rows))
h = 0.2
for k, (col, lab, colr) in enumerate((("s1_effect_size", "STEP 1", "#2a78d6"), ("s1adj_effect_size", "STEP 1 adjusted", "#9ec2ef"),
                                      ("s2_effect_size", "STEP 2", "#1baf7a"), ("s2adj_effect_size", "STEP 2 adjusted", "#a6dcc6"))):
    b.barh([i + (k - 1.5) * h for i in y], [r[col] for _, r in rows], h, color=colr, label=lab)
b.set_yticks(list(y), [gname for gname, _ in rows], fontsize=8); b.invert_yaxis()
b.axvline(0, color=INK, lw=0.6)
b.set_xlabel("effect of semaglutide vs placebo (baseline s.d.)", fontsize=9)
b.set_title("b  named proteins: pancreas enzymes stay, most others follow weight", fontsize=9, loc="left")
b.legend(fontsize=7, frameon=False, loc="lower right")
for ax in (a, b):
    ax.spines[["top", "right"]].set_visible(False); ax.tick_params(labelsize=8)
fig.suptitle("Semaglutide 2.4 mg vs placebo, serum SomaScan v4.1, week 68 (summary statistics of Maretty et al., Nat Med 2025)", fontsize=9)
fig.tight_layout()
fig.savefig(HERE / "semaglutide_step_proteome.png", dpi=150)
print("wrote", HERE / "semaglutide_step_proteome.png")
