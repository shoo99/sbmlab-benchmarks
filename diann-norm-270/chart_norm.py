"""Figure for the normalization post: (left) human per-run medians; (middle) yeast/E. coli medians, truth dashed; (right) human false calls (limma)."""
import csv, re, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
K = ["default", "no_rt_norm", "no_norm", "no_norm_then_median"]
N = {"default": "default", "no_rt_norm": "--no-rt-norm", "no_norm": "--no-norm", "no_norm_then_median": "--no-norm, then run median"}
C = dict(zip(K, ["#4C72B0", "#8fa9d6", "#d1495b", "#e6a23c"]))
S = {r["set"]: r for r in csv.DictReader(open("norm_calls.csv"))}
med = {}
for l in open("calls_norm.out").read().split("relative to their mean")[1].splitlines():
    p = l.split()
    if len(p) == 7 and p[0] in K: med[p[0]] = [float(v) for v in p[1:]]
fig, a = plt.subplots(1, 3, figsize=(15, 4.8))
for k in K: a[0].plot(range(6), med[k], "o-", color=C[k], label=N[k].replace("\n", " "))
a[0].axhline(0, color="k", lw=.7, ls="--"); a[0].set_xticks(range(6)); a[0].set_xticklabels(["A1","A2","A3","B1","B2","B3"]); a[0].set_ylim(-.15, .24)
a[0].set_ylabel("human median per run (log2, relative)"); a[0].legend(frameon=False, fontsize=8, loc="upper left"); a[0].set_title("Human protein is constant: runs should be level", fontsize=10)
for j, (s, t, n) in enumerate([("med_H", 0, "human"), ("med_Y", -1, "yeast"), ("med_E", 2, "E. coli")]):
    for i, k in enumerate(K):
        v = float(S[k][s]) - t; a[1].bar(j + (i - 1.5) * .2, v, .2, color=C[k]); a[1].text(j + (i - 1.5) * .2, v + (.005 if v >= 0 else -.005), f"{v:+.2f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=6)
a[1].axhline(0, color="k", lw=.7); a[1].set_xticks(range(3)); a[1].set_xticklabels(["human (0)", "yeast (−1)", "E. coli (+2)"]); a[1].set_ylabel("median log2(B/A) minus truth"); a[1].set_ylim(-.16, .19)
a[1].set_title("Error of the median ratio", fontsize=10)
K6 = K[:3] + ["no_norm_then_median", "no_norm_then_centred_median", "no_norm_then_mode"]
N.update(no_norm_then_median="then\nrun\nmedian", no_norm_then_centred_median="then\ncentred\nmedian", no_norm_then_mode="then\ncentred\nmode")
C.update(no_norm_then_centred_median="#eec07f", no_norm_then_mode="#7fb77e")
for i, k in enumerate(K6):
    v = int(S[k]["H_called"]); a[2].bar(i, v, color=C[k]); a[2].text(i, v + 40, f"{v:,}", ha="center", fontsize=9)
a[2].set_xticks(range(6)); a[2].set_xticklabels([N[k] for k in K6], fontsize=7); a[2].set_ylim(0, 3700)
a[2].set_ylabel("human proteins called changed"); a[2].set_title("False positives, limma at 5% FDR (5,410 human)", fontsize=10)
fig.suptitle("DIA-NN 2.7.0 normalization settings on PXD028735 SWATH, 3 vs 3, known ratios (8,353 proteins with values in all six runs)", fontsize=11); fig.tight_layout(); fig.savefig("diann-normalization.png", dpi=130)
