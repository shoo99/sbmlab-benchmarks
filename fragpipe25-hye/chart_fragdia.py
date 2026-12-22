"""Figure for the FragPipe 25.0 / FragDIA post: (left) share within +/-0.5 of the true log2 ratio, all scoreable proteins, per tool;
(right) yeast and E. coli log2(B/A) on proteins FragDIA and DIA-NN 2.3.2 both quantify (density), truth as dashed lines."""
import sys, csv, statistics as st, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
from scipy.stats import gaussian_kde
R = list(csv.DictReader(open("fc_three.csv")))
for r in R: r["fc"] = float(r["fc"])
T = {"Human": 0, "Yeast": -1, "Ecoli": 2}; tools = ["DIA-NN 2.3.2", "DIA-NN 2.7.0", "FragDIA (FragPipe 25.0)"]
col = {"DIA-NN 2.3.2": "#4C72B0", "DIA-NN 2.7.0": "#8fa9d6", "FragDIA (FragPipe 25.0)": "#d1495b"}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 5), gridspec_kw={"width_ratios": [1, 1.1]})
w = 0.26
for i, t in enumerate(tools):
    for j, s in enumerate(T):
        x = [r["fc"] for r in R if r["tool"] == t and r["species"] == s]; v = 100 * sum(abs(f - T[s]) <= .5 for f in x) / len(x)
        a1.bar(j + (i - 1) * w, v, w, color=col[t], label=t if j == 0 else None); a1.text(j + (i - 1) * w, v + 1, f"{v:.0f}", ha="center", fontsize=8)
        a1.text(j + (i - 1) * w, 4, f"n={len(x)}", ha="center", fontsize=6.5, rotation=90, color="white", va="bottom")
a1.set_xticks(range(3)); a1.set_xticklabels(["Human (1:1)", "Yeast (1:2)", "E. coli (4:1)"]); a1.set_ylim(0, 128)
a1.set_ylabel("% of proteins within ±0.5 of the true log2(B/A)"); a1.legend(frameon=False, loc="upper center", ncol=3, fontsize=8)
a1.set_title("All scoreable proteins (≥2 of 3 values per condition)", fontsize=10)
xs = np.linspace(-2.5, 4, 600)
for s in ("Yeast", "Ecoli"):
    for t in ("DIA-NN 2.3.2", "FragDIA (FragPipe 25.0)"):
        x = np.array([r["fc"] for r in R if r["tool"] == t and r["species"] == s and r["shared_with_232"] == "TRUE"])
        a2.plot(xs, gaussian_kde(x)(xs), color=col[t], lw=2, label=f"{t}" if s == "Yeast" else None)
        a2.axvline(np.median(x), color=col[t], lw=1, alpha=.6)
    a2.axvline(T[s], ls="--", color="k", lw=1)
a2.text(-1, a2.get_ylim()[1] * .95, "yeast truth −1", ha="center", fontsize=8); a2.text(2, a2.get_ylim()[1] * .95, "E. coli truth +2", ha="center", fontsize=8)
a2.set_xlabel("log2(B/A)"); a2.set_ylabel("density"); a2.legend(frameon=False, loc="center", fontsize=8)
a2.set_title("Proteins both tools quantify: FragDIA ratios sit further from 0 (thin lines = medians)", fontsize=10)
fig.suptitle("FragDIA (FragPipe 25.0) vs DIA-NN on PXD028735 SWATH, 3 vs 3, known ratios", fontsize=11)
fig.tight_layout(); out = sys.argv[1] if len(sys.argv) > 1 else "fragdia-vs-diann.png"; fig.savefig(out, dpi=130); print("saved", out)
