"""Figures 1 to 4 of the revised entrapment preprint (v2), drawn from files bundled in sbmlab-benchmarks/entrapment-fdr-hye.

Inputs (v2): v2/results/counts_{s1,s2,s3,foreign}.csv, paired_{s1,s2,s3}.csv, single_peptide_{s1,s2,s3,foreign}.csv,
v2/db/entrapment_info_{s1,foreign}.json. v1 files are read only for the MaxQuant and FragPipe searches with the
Arabidopsis entrapment (unprefixed entry names; not rerun): counts.csv (repository root). Intermediate files written by
prepare_extra_v2.py: v2/results/extra/mbr_runs.tsv (distinct transferred precursors) and single_peptide_extra.csv
(single-peptide counts and the stricter cut for every list, including the MaxQuant and FragPipe Arabidopsis searches).
Estimates are recomputed from the counts:
  lower = N_E / (N_T + N_E), with an exact Poisson (Garwood) 95% interval of N_E;  combined = N_E (1 + 1/r) / (N_T + N_E);
  paired = (N_E + N_{E>=s>T} + 2 N_{E>T>=s}) / (N_T + N_E).
Nominal 1%: DIA-NN q <= 0.01, MaxQuant and FragPipe as reported (MaxQuant protein groups at Q-value <= 0.01).
MaxQuant and FragPipe: experiment-wide counts are identical with MBR on and off (one MaxQuant precursor differs in s3),
so the experiment-wide panels show the MBR-off search for them.
Usage: /home/sysoft/dda-clean/rescore/venv-dlfq/bin/python make_figures_v2.py [path to entrapment-fdr-hye]
       -> fig1_design_v2.png ... fig4_single_peptide_v2.png next to this script.
Palette: Okabe-Ito subset (#D55E00, #009E73, #0072B2, #CC79A7), checked with the dataviz validator (CVD and
normal-vision separation pass; #CC79A7 is below 3:1 contrast, so every series is also named on the axis).
"""
import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402



def find_repo():
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).resolve()
    for p in [Path(__file__).resolve().parent, *Path(__file__).resolve().parents]:
        if (p / "v2" / "results" / "counts_s1.csv").exists():
            return p
    return Path("/home/sysoft/sbmlab-benchmarks/entrapment-fdr-hye")


REPO = find_repo()
RES = REPO / "v2" / "results"
OUT = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "savefig.dpi": 300})
INK, MUTED, GRID, SURF = "#1a1a1a", "#555555", "#d9d9d9", "#ffffff"
COL = {"maxquant": "#D55E00", "fragpipe": "#009E73", "SWATH": "#0072B2", "Orbi": "#CC79A7"}
SEEDS = ("s1", "s2", "s3")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


# ---- exact Poisson interval (as numbers_v2.py), standard library only
def _gammainc_lower(a, x):
    if x <= 0:
        return 0.0
    if x < a + 1:
        s, term, n = 1.0 / a, 1.0 / a, 0
        while abs(term) > 1e-15 * s and n < 10000:
            n += 1
            term *= x / (a + n)
            s += term
        return s * math.exp(-x + a * math.log(x) - math.lgamma(a))
    b, c, d = x + 1 - a, 1e300, 1 / (x + 1 - a)
    h = d
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return 1 - math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def chi2_ppf(p, k):
    lo, hi = 0.0, max(10.0, 10 * k)
    for _ in range(200):
        mid = (lo + hi) / 2
        if _gammainc_lower(k / 2, mid / 2) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def poisson_ci(n):
    return (0.0 if n == 0 else chi2_ppf(0.025, 2 * n) / 2), chi2_ppf(0.975, 2 * (n + 1)) / 2


# ---- data: key (inst, engine, design, mbr, level) -> dict
def parse(search):
    w = search.split()
    if w[0] == "DIA-NN":
        return {"orbi": "Orbi", "swath": "SWATH"}[w[1]], "diann", w[2], w[4]
    return "DDA", w[0].lower(), w[1], w[3]


C, P, S = {}, {}, {}
for d in SEEDS + ("foreign",):
    for r in read(RES / f"counts_{d}.csv"):
        if r["threshold"] in ("0.01", "reported"):
            C[parse(r["search"]) + (r["level"],)] = r
    for r in read(RES / f"single_peptide_{d}.csv"):
        S[parse(r["search"])] = r
for d in SEEDS:
    for r in read(RES / f"paired_{d}.csv"):
        P[parse(r["search"]) + (r["level"],)] = r
# v1: MaxQuant and FragPipe with the Arabidopsis entrapment (verified raw files)
for r in read(REPO / "counts.csv"):
    if r["engine"] in ("maxquant", "fragpipe") and "shuffled" not in r["search"] and r["threshold"] in ("0.01", "reported"):
        C[("DDA", r["engine"], "foreign", r["mbr"], r["level"])] = r
for r in read(RES / "extra" / "single_peptide_extra.csv"):
    if r["engine"] in ("maxquant", "fragpipe"):
        S[("DDA", r["engine"], r["design"], "off")] = r
MBRX = {(r["engine"], r["design"], r["list"]): r for r in read_tsv(RES / "extra" / "mbr_runs.tsv")}
for r in []:
    if r["engine"] in ("maxquant", "fragpipe") and r["entrapment"] == "foreign":
        S[("DDA", r["engine"], "foreign", r["mbr"])] = r
info_s = json.loads((REPO / "v2/db/entrapment_info_s1.json").read_text())
info_f = json.loads((REPO / "v2/db/entrapment_info_foreign.json").read_text())


def est(key):
    r = C.get(key)
    if r is None:
        return None
    nt, ne, rr = int(r["n_target"]), int(r["n_entrapment"]), float(r["r"])
    n = nt + ne
    a, b = poisson_ci(ne)
    out = {"lower": 100 * ne / n, "ci": (100 * a / n, 100 * b / n), "combined": 100 * ne * (1 + 1 / rr) / n,
           "combined_upper": 100 * b * (1 + 1 / rr) / n,
           "nt": nt, "ne": ne, "paired": None}
    p = P.get(key)
    if p:
        out["paired"] = 100 * (int(p["n_entrapment"]) + int(p["n_E_ge_s_gt_T"]) + 2 * int(p["n_E_gt_T_ge_s"])) / \
            (int(p["n_target"]) + int(p["n_entrapment"]))
    return out


def style(ax, xlabel="estimated FDP (%)", line=True):
    if line:
        ax.axvline(1.0, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
    ax.set_xlabel(xlabel, color=INK)
    ax.tick_params(colors=INK)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(GRID)


# ---------------------------------------------------------------- Figure 1: design
def box(ax, x, y, w, h, title, lines):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.01,rounding_size=0.015", fc="#f2f2f2", ec="#888888", lw=0.8))
    ax.text(x + 0.012, y + h - 0.03, title, fontsize=8.5, fontweight="bold", va="top", color=INK)
    ax.text(x + 0.012, y + h - 0.085, "\n".join(lines), fontsize=7.1, va="top", color=INK, linespacing=1.35)


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1))


fig, ax = plt.subplots(figsize=(7.6, 4.4))
ax.set_axis_off()
ax.set_xlim(-0.01, 1.01)
ax.set_ylim(-0.01, 1.0)
box(ax, 0.0, 0.58, 0.235, 0.40, "Sample",
    ["PRIDE PXD028735:", "human / yeast / E. coli", "mixtures A and B,", "3 preparations each", "", "6 Orbitrap DDA runs",
     "6 TripleTOF 6600+ SWATH", "6 Orbitrap DIA runs"])
box(ax, 0.0, 0.0, 0.235, 0.55, "Database",
    [f"{info_s['target_proteins']:,} targets plus", "shuffled (FDRBench):", f"  3 seeds, r = {info_s['r_peptides']:.3f},",
     "  one twin per peptide", "or shuffled (many-to-one):", "  several twins per", "  shared peptide;", "  FragPipe: 3 seeds",
     f"or Arabidopsis {info_f['entrapment_proteins']:,}:", f"  r = {info_f['r_peptides']:.2f} (pep),", f"  {info_f['r_proteins']:.2f} (prot)"])
box(ax, 0.27, 0.0, 0.225, 0.98, "Searches",
    ["MaxQuant 2.8.1", "  Orbitrap DDA", "FragPipe 24.0", "  Orbitrap DDA", "DIA-NN 2.3.2", "  SWATH", "  Orbitrap DIA", "",
     "MBR off and on;", "target-only baselines;", "repeats: FragPipe on/off,", "MaxQuant off, DIA-NN on"])
box(ax, 0.53, 0.0, 0.215, 0.98, "Counted at 1%",
    ["precursors", "peptides", "protein groups", "", "per run:", "  run x precursor", "  MBR transfers only", "  (MaxQuant, FragPipe)", "",
     "entrapment = all", "proteins ENTRAP_;", "shared = target"])
box(ax, 0.78, 0.0, 0.22, 0.98, "Estimated FDP",
    ["lower bound", "  N_E / (N_T + N_E)", "combined", "  N_E(1+1/r)/(N_T+N_E)", "paired (shuffled only)", "", "per list, Wen et al.:",
     "lower > 1%: failure", "upper <= 1%: control", "otherwise inconclusive", "", "95% Poisson intervals", "per seed and pooled"])
arrow(ax, 0.235, 0.78, 0.27, 0.78)
arrow(ax, 0.235, 0.33, 0.27, 0.33)
arrow(ax, 0.495, 0.5, 0.53, 0.5)
arrow(ax, 0.745, 0.5, 0.78, 0.5)
fig.savefig(OUT / "fig1_design_v2.png", bbox_inches="tight", facecolor=SURF)
plt.close(fig)

# ---------------------------------------------------------------- Figure 2: estimates per seed and design
GROUPS = [("DDA", "maxquant", "off", "MaxQuant 2.8.1"), ("DDA", "fragpipe", "off", "FragPipe 24.0"),
          ("SWATH", "diann", "off", "DIA-NN SWATH, MBR off"), ("SWATH", "diann", "on", "DIA-NN SWATH, MBR on"),
          ("Orbi", "diann", "off", "DIA-NN Orbitrap DIA, MBR off"), ("Orbi", "diann", "on", "DIA-NN Orbitrap DIA, MBR on")]
DESIGNS = [("s1", "shuffled s1"), ("s2", "shuffled s2"), ("s3", "shuffled s3"), ("foreign", "Arabidopsis")]
LEVELS = [("precursor", "a  Precursors", 1.1), ("peptide", "b  Peptides", 1.1), ("protein", "c  Protein groups", 2.8)]
fig, axs = plt.subplots(1, 3, figsize=(7.4, 7.2), sharey=True, gridspec_kw={"width_ratios": [1, 1, 1.6]})
ylab, ypos = [], []
step = len(DESIGNS) + 1
for ax, (level, title, xmax) in zip(axs, LEVELS):
    for g, (inst, eng, mbr, glab) in enumerate(GROUPS):
        colour = COL[eng] if inst == "DDA" else COL[inst]
        for j, (d, dlab) in enumerate(DESIGNS):
            y = -(g * step + j)
            e = est((inst, eng, d, mbr, level))
            if e is None:
                continue
            ax.plot(e["ci"], [y, y], color=colour, lw=1, alpha=0.55, zorder=2)
            ax.plot([e["lower"]], [y], "|", ms=7, color=colour, mew=1.8, zorder=3)
            if e["paired"] is not None:
                ax.plot([e["paired"]], [y], "D", ms=4.6, color=INK, mec=SURF, mew=0.7, zorder=5)
            ax.plot([e["combined"], e["combined_upper"]], [y, y], color=colour, lw=0.8, alpha=0.55, ls=(0, (2, 1.5)), zorder=2)
            ax.plot([e["combined"]], [y], "o" if d == "foreign" else "s", ms=5, mfc=SURF, mec=colour, mew=1.3, zorder=4)
            if ax is axs[0]:
                ylab.append(f"{glab}: {dlab}" if j == 0 else dlab)
                ypos.append(y)
        if g:
            ax.axhline(-(g * step) + 1, color=GRID, lw=0.8)
    style(ax)
    ax.set_xlim(0, xmax)
    ax.set_title(title, loc="left", color=INK)
axs[0].set_yticks(ypos, ylab)
for t, (g, j) in zip(axs[0].get_yticklabels(), [(g, j) for g in range(len(GROUPS)) for j in range(len(DESIGNS))]):
    if j == 0:
        t.set_fontweight("bold")
axs[0].set_ylim(-(len(GROUPS) * step) + 1.4, 0.8)
handles = [plt.Line2D([], [], color=MUTED, lw=1, alpha=0.6, marker="|", ms=7, mew=1.8, label="lower bound (tick) with exact 95% Poisson interval (line)"),
           plt.Line2D([], [], color=INK, lw=0, marker="D", ms=4.6, mec=SURF, label="paired estimate (shuffled entrapment)"),
           plt.Line2D([], [], color=MUTED, lw=0.8, ls=(0, (2, 1.5)), marker="s", ms=5, mfc=SURF, mew=1.3, label="combined estimate, shuffled (square) or Arabidopsis (circle); dotted: to its upper 95% limit"),
           plt.Line2D([], [], color=MUTED, lw=1, ls=(0, (4, 3)), label="nominal 1%")]
fig.legend(handles=handles, loc="lower left", ncol=1, frameon=False, bbox_to_anchor=(0.01, 0.0))
fig.tight_layout(rect=(0, 0.09, 1, 1))
fig.savefig(OUT / "fig2_estimates_v2.png", facecolor=SURF, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 3: per run and MBR transfers (shuffled, s1-s3)
items = []
for eng, lab in (("maxquant", "MaxQuant 2.8.1"), ("fragpipe", "FragPipe 24.0")):
    items += [(f"{lab}: per run, MBR off" + (" (MS/MS + MBC)" if eng == "fragpipe" else ""), ("DDA", eng, "off", "precursor_run"), COL[eng]),
              (f"{lab}: per run, MBR on", ("DDA", eng, "on", "precursor_run"), COL[eng]),
              (f"{lab}: transfers only", ("DDA", eng, "on", "precursor_run_mbr"), COL[eng])]
for inst, lab in (("SWATH", "DIA-NN SWATH"), ("Orbi", "DIA-NN Orbitrap DIA")):
    items += [(f"{lab}: per run, MBR off", (inst, "diann", "off", "precursor_run"), COL[inst]),
              (f"{lab}: per run, MBR on", (inst, "diann", "on", "precursor_run"), COL[inst])]
fig, ax = plt.subplots(figsize=(7.2, 5.0))
ylab, ypos = [], []
for i, (lab, (inst, eng, mbr, level), colour) in enumerate(items):
    for j, s in enumerate(SEEDS):
        y = -(i * 4 + j)
        e = est((inst, eng, s, mbr, level))
        ax.plot(e["ci"], [y, y], color=colour, lw=1, alpha=0.55, zorder=2)
        ax.plot([e["lower"]], [y], "|", ms=7, color=colour, mew=1.8, zorder=3)
        ax.plot([e["combined"]], [y], "s", ms=5, mfc=SURF, mec=colour, mew=1.3, zorder=4)
        lab_ = f"{e['ne']:,} of {e['nt'] + e['ne']:,}"
        if level == "precursor_run_mbr":
            lab_ += f" ({int(MBRX[(eng, s, 'transfers')]['precursors_entrapment'])} precursors)"
        ax.text(e["combined"] + 0.012, y, lab_, va="center", fontsize=6.0, color=MUTED)
        ylab.append(f"{lab}  {s}" if j == 0 else s)
        ypos.append(y)
    if i:
        ax.axhline(-(i * 4) + 1.5, color=GRID, lw=0.8)
style(ax, "estimated FDP (%), run x precursor identifications, shuffled entrapment", line=False)
ax.set_xlim(0, 0.6)
ax.set_yticks(ypos, ylab)
for t in ax.get_yticklabels():
    if "  s1" in t.get_text():
        t.set_fontweight("bold")
ax.set_ylim(-(len(items) * 4) + 1.5, 0.8)
handles = [plt.Line2D([], [], color=MUTED, lw=1, alpha=0.6, marker="|", ms=7, mew=1.8, label="lower bound with 95% Poisson interval"),
           plt.Line2D([], [], color=MUTED, lw=0, marker="s", ms=5, mfc=SURF, mew=1.3, label="combined estimate (r = 1)")]
ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.45, -0.09), ncol=2, frameon=False)
fig.savefig(OUT / "fig3_per_run_mbr_v2.png", facecolor=SURF, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 4: single-peptide groups; two-peptide rule vs matched stricter cut
rows4 = [("DDA", "maxquant", "off", "MaxQuant 2.8.1"), ("DDA", "fragpipe", "off", "FragPipe 24.0"),
         ("SWATH", "diann", "off", "DIA-NN SWATH, MBR off"), ("SWATH", "diann", "on", "DIA-NN SWATH, MBR on"),
         ("Orbi", "diann", "off", "DIA-NN Orbitrap DIA, MBR off"), ("Orbi", "diann", "on", "DIA-NN Orbitrap DIA, MBR on")]
fig, axs = plt.subplots(1, 2, figsize=(7.4, 6.4), sharey=True)
ylab, ypos = [], []
for g, (inst, eng, mbr, glab) in enumerate(rows4):
    colour = COL[eng] if inst == "DDA" else COL[inst]
    for j, (d, dlab) in enumerate(DESIGNS):
        y = -(g * step + j)
        r = S.get((inst, eng, d, mbr))
        if r is None:
            continue
        ne, nt = int(r["n_entrapment_groups"]), int(r["n_target_groups"])
        axs[0].plot([100 * int(r["target_1pep"]) / nt, 100 * int(r["entrapment_1pep"]) / ne], [y, y], color=GRID, lw=1.2, zorder=1)
        axs[0].plot([100 * int(r["entrapment_1pep"]) / ne], [y], "o", ms=5.5, color=colour, mec=SURF, mew=0.8, zorder=3)
        axs[0].plot([100 * int(r["target_1pep"]) / nt], [y], "o", ms=5.5, mfc=SURF, mec=colour, mew=1.3, zorder=3)
        if r.get("two_pep_entrapment") not in (None, ""):
            tp, st = int(r["two_pep_entrapment"]), int(r["stricter_entrapment"])
            axs[1].plot([tp, st], [y, y], color=GRID, lw=1.2, zorder=1)
            axs[1].plot([tp], [y], "o", ms=5.5, color=colour, mec=SURF, mew=0.8, zorder=3)
            axs[1].plot([st], [y], "s", ms=5.5, mfc=SURF, mec=colour, mew=1.3, zorder=4)
            axs[1].text(max(tp, st) + 0.6, y, f"of {ne}", va="center", fontsize=6.0, color=MUTED)
        ylab.append(f"{glab}: {dlab}" if j == 0 else dlab)
        ypos.append(y)
    if g:
        for ax in axs:
            ax.axhline(-(g * step) + 1, color=GRID, lw=0.8)
for ax in axs:
    style(ax, line=False)
axs[0].set_xlabel("protein groups resting\non one peptide (%)")
axs[0].set_xlim(0, 100)
axs[0].set_title("a  Single-peptide share", loc="left")
axs[1].set_xlabel("entrapment groups left\n(same number of target groups kept)")
axs[1].set_xlim(0, 22)
axs[1].set_title("b  Two-peptide rule vs stricter protein cut", loc="left")
axs[0].set_yticks(ypos, ylab)
for t in axs[0].get_yticklabels():
    if ":" in t.get_text():
        t.set_fontweight("bold")
axs[0].set_ylim(-(len(rows4) * step) + 1.4, 0.8)
h0 = [plt.Line2D([], [], lw=0, marker="o", ms=5.5, color=MUTED, mec=SURF, label="entrapment groups"),
      plt.Line2D([], [], lw=0, marker="o", ms=5.5, mfc=SURF, mec=MUTED, mew=1.3, label="target groups")]
axs[0].legend(handles=h0, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=1, frameon=False)
h1 = [plt.Line2D([], [], lw=0, marker="o", ms=5.5, color=MUTED, mec=SURF, label="two-peptide rule"),
      plt.Line2D([], [], lw=0, marker="s", ms=5.5, mfc=SURF, mec=MUTED, mew=1.3, label="stricter cut, engine ranking")]
axs[1].legend(handles=h1, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=1, frameon=False)
fig.tight_layout()
fig.savefig(OUT / "fig4_single_peptide_v2.png", facecolor=SURF, bbox_inches="tight")
plt.close(fig)
print("wrote fig1_design_v2.png, fig2_estimates_v2.png, fig3_per_run_mbr_v2.png, fig4_single_peptide_v2.png")
