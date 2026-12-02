"""Every derived number of the revised manuscript (entrapment v2), recomputed from sbmlab-benchmarks/entrapment-fdr-hye/v2.

Reads v2/results/{counts,paired,paired_lib,single_peptide}_{s1,s2,s3,foreign,s1_repeat}.csv and v2/db/*.json, keeps the
file and line of every row used, and prints one line per number:  key <tab> value <tab> source file:line <tab> calculation
Designs: s1, s2, s3 = shuffled entrapment (FDRBench, seeds 1-3, r = 1); foreign = Arabidopsis (r_pep 0.4065, r_prot 0.4596).
Instruments: DDA (MaxQuant, FragPipe; Orbitrap DDA), Orbi (DIA-NN, Orbitrap DIA), SWATH (DIA-NN, TripleTOF SWATH).
  lower     = N_E / (N_T + N_E);  lower CI = exact Poisson (Garwood) 95% interval of N_E over (N_T + N_E)
  combined  = N_E (1 + 1/r) / (N_T + N_E)
  paired    = (N_E + N_{E>=s>T} + 2 N_{E>T>=s}) / (N_T + N_E)          (shuffled designs only)
  lost      = 1 - N_T / N_T(target-only search, same engine and settings)
  seed summary: min, max and mean over s1-s3
  pooled    sums of N_E and N_T + N_E over s1-s3, with Garwood intervals; Pearson chi-square of the entrapment fraction
            across seeds (2 df); combined_upper95 = upper Garwood limit of N_E times (1 + 1/r)/(N_T + N_E)
  paired_ties = paired with ties counted as E > T
Usage: python3 numbers_v2.py [path to entrapment-fdr-hye] > numbers_v2.tsv   (standard library only; without an argument the
       repository is the first parent folder of this script that holds v2/results)
"""
import csv
import json
import math
import sys
from pathlib import Path



def find_repo():
    """the repository folder entrapment-fdr-hye: argument 1, else the first parent of this script that holds v2/results"""
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).resolve()
    for p in [Path(__file__).resolve().parent, *Path(__file__).resolve().parents]:
        if (p / "v2" / "results" / "counts_s1.csv").exists():
            return p
    return Path("/home/sysoft/sbmlab-benchmarks/entrapment-fdr-hye")


REPO = find_repo()
RES, DB = REPO / "v2" / "results", REPO / "v2" / "db"
SEEDS = ("s1", "s2", "s3")
out = []


def emit(key, value, src, calc=""):
    out.append((key, value, src, calc))


def rows(name):
    with open(RES / name, newline="") as fh:
        for i, r in enumerate(csv.DictReader(fh), start=2):
            r["_src"] = f"v2/results/{name}:{i}"
            yield r


def pct(x, d=2):
    return f"{100 * x:.{d}f}%"


def parse(search):
    """'DIA-NN orbi s1 MBR on' -> (inst, engine, design, mbr, extra)"""
    w = search.split()
    if w[0] == "DIA-NN":
        inst, eng, design, mbr = {"orbi": "Orbi", "swath": "SWATH"}[w[1]], "diann", w[2], w[4]
        extra = " ".join(w[5:])
    else:
        inst, eng, design, mbr = "DDA", w[0].lower(), w[1], w[3]
        extra = " ".join(w[4:])
    return inst, eng, design, mbr, extra


# ---- exact Poisson interval (Garwood) without scipy: chi-square quantiles by bisection on the regularised gamma
def _gammainc_lower(a, x):
    if x <= 0:
        return 0.0
    if x < a + 1:                                   # series
        s, term, n = 1.0 / a, 1.0 / a, 0
        while abs(term) > 1e-15 * s and n < 10000:
            n += 1
            term *= x / (a + n)
            s += term
        return s * math.exp(-x + a * math.log(x) - math.lgamma(a))
    b, c, d = x + 1 - a, 1e300, 1 / (x + 1 - a)     # continued fraction for the upper part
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


def poisson_ci(n, alpha=0.05):
    lo = 0.0 if n == 0 else chi2_ppf(alpha / 2, 2 * n) / 2
    hi = chi2_ppf(1 - alpha / 2, 2 * (n + 1)) / 2
    return lo, hi


# ---- databases
for d in ("s1", "s2", "s3", "foreign"):
    info = json.loads((DB / f"entrapment_info_{d}.json").read_text())
    src = f"v2/db/entrapment_info_{d}.json"
    for k in ("target_proteins", "entrapment_proteins", "r_peptides", "r_proteins", "target_peptides_with_more_than_one_twin",
              "entrapment_peptides_with_more_than_one_target", "twins_equal_to_their_target", "entrapment_starting_with_M",
              "targets_starting_with_M", "target_peptides_0mc_7-30", "target_peptides", "entrapment_peptides"):
        if k in info:
            emit(f"db.{d}.{k}", info[k], src)
    for rule, v in info.get("r_by_digestion", {}).items():
        emit(f"db.{d}.r.{rule}", v["r"], src)
        emit(f"db.{d}.equal_to_target.{rule}", v["entrapment_equal_to_target"], src)

# ---- counts
C = {}
for d in ("s1", "s2", "s3", "foreign", "s1_repeat"):
    for r in rows(f"counts_{d}.csv"):
        if r["threshold"] not in ("0.01", "reported"):
            continue
        inst, eng, design, mbr, extra = parse(r["search"])
        C[(inst, eng, design, mbr, extra, r["level"])] = r
P, PL = {}, {}
for d in SEEDS + ("s1_repeat",):
    for r in rows(f"paired_{d}.csv"):
        inst, eng, design, mbr, extra = parse(r["search"])
        P[(inst, eng, design, mbr, extra, r["level"])] = r
for d in SEEDS:
    for r in rows(f"paired_lib_{d}.csv"):
        inst, eng, design, mbr, extra = parse(r["search"])
        if mbr == "on":                                # first-pass reports have Lib.* q-values = 0 (not computed)
            PL[(inst, eng, design, mbr, r["level"])] = r


def est(r):
    nt, ne, rr = int(r["n_target"]), int(r["n_entrapment"]), float(r["r"])
    n = nt + ne
    return nt, ne, ne / n, ne * (1 + 1 / rr) / n


def paired_val(r):
    pt, pe = int(r["n_target"]), int(r["n_entrapment"])
    return (pe + int(r["n_E_ge_s_gt_T"]) + 2 * int(r["n_E_gt_T_ge_s"])) / (pt + pe)


SUMMARY, UPPER, PNUM = {}, {}, {}
for key, r in sorted(C.items()):
    inst, eng, design, mbr, extra, level = key
    tag = f"{inst}.{eng}.{design}.mbr_{mbr}{'.' + extra.replace(' ', '_') if extra else ''}.{level}"
    nt, ne, lo, co = est(r)
    emit(f"count.{tag}.N_T", nt, r["_src"])
    emit(f"count.{tag}.N_E", ne, r["_src"])
    emit(f"est.{tag}.lower", pct(lo), r["_src"], "N_E/(N_T+N_E)")
    a, b = poisson_ci(ne)
    emit(f"est.{tag}.lower_ci95", f"{pct(a / (nt + ne))} to {pct(b / (nt + ne))}", r["_src"], "Garwood 95% CI of N_E / (N_T+N_E)")
    emit(f"est.{tag}.lower_upper95_3dp", pct(b / (nt + ne), 3), r["_src"], "upper Garwood limit of the lower bound, 3 decimals")
    emit(f"est.{tag}.combined", pct(co), r["_src"], "N_E(1+1/r)/(N_T+N_E)")
    cu = b * (1 + 1 / float(r["r"])) / (nt + ne)
    emit(f"est.{tag}.combined_upper95", pct(cu), r["_src"], "upper Garwood limit of N_E, times (1+1/r)/(N_T+N_E)")
    UPPER[key] = cu
    if r.get("n_baseline_target"):
        emit(f"lost.{tag}", pct(1 - nt / int(r["n_baseline_target"]), 1), r["_src"], "1 - N_T/N_T(target-only)")
    pr = P.get(key)
    if pr:
        pv = paired_val(pr)
        emit(f"est.{tag}.paired", pct(pv), pr["_src"], "(N_E + N_E>=s>T + 2 N_E>T>=s)/(N_T+N_E)")
        pt = (int(pr["n_entrapment"]) + int(pr["n_E_ge_s_gt_T"]) + 2 * (int(pr["n_E_gt_T_ge_s"]) + int(pr["n_ties"]))) / \
            (int(pr["n_target"]) + int(pr["n_entrapment"]))
        emit(f"est.{tag}.paired_ties", pct(pt), pr["_src"], "ties counted as E>T: (N_E + N_E>=s>T + 2 (N_E>T>=s + ties))/(N_T+N_E)")
        PNUM.setdefault((inst, eng, mbr, level), {})[design] = (int(pr["n_entrapment"]) + int(pr["n_E_ge_s_gt_T"]) + 2 * int(pr["n_E_gt_T_ge_s"]))
        for k in ("n_E_ge_s_gt_T", "n_E_gt_T_ge_s", "n_ties", "n_unpaired"):
            emit(f"paired.{tag}.{k}", pr[k], pr["_src"])
        if not extra:
            SUMMARY.setdefault((inst, eng, mbr, level), {})[design] = (lo, pv, co, ne, nt)
    elif not extra and (design == "foreign" or level == "precursor"):   # precursors have no paired estimate
        SUMMARY.setdefault((inst, eng, mbr, level), {})[design] = (lo, None, co, ne, nt)
    pl = PL.get((inst, eng, design, mbr, level))
    if pl and not extra:
        emit(f"est.{tag}.paired_libq", pct(paired_val(pl)), pl["_src"], "paired with Lib.Q.Value / Lib.PG.Q.Value (MBR on only)")
        emit(f"count.{tag}.N_E_libq", pl["n_entrapment"], pl["_src"])

# ---- seed summaries (shuffled designs)
for (inst, eng, mbr, level), d in sorted(SUMMARY.items()):
    sv = [d[s] for s in SEEDS if s in d]
    if len(sv) < 3:
        continue
    for i, name in ((0, "lower"), (1, "paired"), (2, "combined")):
        v = [x[i] for x in sv]
        if None in v:
            continue
        emit(f"seeds.{inst}.{eng}.mbr_{mbr}.{level}.{name}", f"{pct(min(v))} to {pct(max(v))} (mean {pct(sum(v) / 3)})",
             "counts_s1-s3 / paired_s1-s3", "min to max over seeds")
    emit(f"seeds.{inst}.{eng}.mbr_{mbr}.{level}.N_E", " / ".join(str(x[3]) for x in sv), "counts_s1-s3", "s1 / s2 / s3")
    emit(f"seeds.{inst}.{eng}.mbr_{mbr}.{level}.verdict",
         "controlled (combined <= 1% all seeds)" if all(x[2] <= 0.01 for x in sv) else
         "controlled by paired (paired <= 1% all seeds)" if all(x[1] is not None and x[1] <= 0.01 for x in sv) else
         "failed (lower > 1% all seeds)" if all(x[0] > 0.01 for x in sv) else
         "inconclusive (lower <= 1% < upper)", "counts_s1-s3 / paired_s1-s3", "Wen et al. three-way rule per seed")

# ---- seeds pooled (the three shuffled databases as one sample), Garwood intervals, and homogeneity across seeds
for (inst, eng, mbr, level), d in sorted(SUMMARY.items()):
    if not all(s_ in d for s_ in SEEDS):
        continue
    ne = sum(d[s_][3] for s_ in SEEDS)
    n = sum(d[s_][3] + d[s_][4] for s_ in SEEDS)
    a, b = poisson_ci(ne)
    tag = f"pooled.{inst}.{eng}.mbr_{mbr}.{level}"
    src = "counts_s1-s3 / paired_s1-s3"
    emit(f"{tag}.N_E", ne, src, "sum over s1-s3")
    emit(f"{tag}.N", n, src, "sum of N_T + N_E over s1-s3")
    emit(f"{tag}.lower", pct(ne / n), src, "pooled N_E / pooled (N_T+N_E)")
    emit(f"{tag}.lower_ci95", f"{pct(a / n)} to {pct(b / n)}", src, "Garwood")
    emit(f"{tag}.combined", pct(2 * ne / n), src, "r = 1")
    emit(f"{tag}.combined_upper95", pct(2 * b / n), src, "upper Garwood limit times (1+1/r)/N, r = 1")
    if (inst, eng, mbr, level) in PNUM and all(s_ in PNUM[(inst, eng, mbr, level)] for s_ in SEEDS):
        emit(f"{tag}.paired", pct(sum(PNUM[(inst, eng, mbr, level)][s_] for s_ in SEEDS) / n), src, "pooled numerator / pooled N")
    # Pearson chi-square, 3 seeds x (entrapment, target), 2 df; p = exp(-x/2) for 2 df
    p_all = ne / n
    x2 = 0.0
    for s_ in SEEDS:
        ni = d[s_][3] + d[s_][4]
        for obs, exp in ((d[s_][3], ni * p_all), (d[s_][4], ni * (1 - p_all))):
            x2 += (obs - exp) ** 2 / exp if exp else 0.0
    emit(f"{tag}.chi2_seeds", f"{x2:.2f}", src, "Pearson chi-square, entrapment vs target by seed, 2 df")
    emit(f"{tag}.chi2_seeds_p", f"{math.exp(-x2 / 2):.2f}", src, "p = exp(-chi2/2) (2 df)")
    # quasi-Poisson widening: dispersion phi = max(1, chi2/df); limits moved away from N_E by sqrt(phi)
    phi = max(1.0, x2 / 2)
    k = math.sqrt(phi)
    a_od, b_od = max(0.0, ne - k * (ne - a)), ne + k * (b - ne)
    emit(f"{tag}.dispersion", f"{phi:.2f}", src, "max(1, chi2_seeds / 2)")
    emit(f"{tag}.lower_ci95_od", f"{pct(a_od / n)} to {pct(b_od / n)}", src,
         "Garwood limits widened by sqrt(dispersion) around N_E")
    emit(f"{tag}.combined_upper95_od", pct(2 * b_od / n), src, "widened upper limit times (1+1/r)/N, r = 1")

# ---- lists classified as controlled whose combined upper 95% limit exceeds 1%
for key, cu in sorted(UPPER.items()):
    inst, eng, design, mbr, extra, level = key
    if extra or level not in ("precursor", "peptide", "protein"):
        continue
    r = C[key]
    nt, ne, lo, co = est(r)
    pv = None
    if key in P:
        pv = paired_val(P[key])
    controlled = co <= 0.01 or (pv is not None and pv <= 0.01)
    if controlled and cu > 0.01:
        emit(f"upper_above_1pct.{inst}.{eng}.{design}.mbr_{mbr}.{level}", f"combined {pct(co)}, upper 95% {pct(cu)}", r["_src"],
             "controlled by Wen's rule at the point estimate, but the combined upper 95% limit exceeds 1%")

# precursor and peptide ranges over all searches and seeds
for name, idx in (("lower", 0), ("combined", 2), ("paired", 1)):
    v = [(d[s][idx], f"{k}.{s}") for k, d in SUMMARY.items() if k[3] in ("precursor", "peptide") for s in d if d[s][idx] is not None]
    emit(f"range.prec_pep.{name}", f"{pct(min(v)[0])} ({min(v)[1]}) to {pct(max(v)[0])} ({max(v)[1]})", "counts/paired v2",
         "min/max over engines, instruments, MBR, designs, seeds")

v = [(cu, f"{k[0]}.{k[1]}.{k[2]}.mbr_{k[3]}.{k[5]}") for k, cu in UPPER.items() if not k[4] and k[5] in ("precursor", "peptide")]
emit("range.prec_pep.combined_upper95_max", f"{pct(max(v)[0])} ({max(v)[1]})", "counts v2", "largest upper 95% limit of a combined estimate")

# ---- MBR accounting (DDA): per run MBR off + transfers = per run MBR on
for eng in ("maxquant", "fragpipe"):
    for s in SEEDS:
        on, off, tr = (C[("DDA", eng, s, m, "", lev)] for m, lev in (("on", "precursor_run"), ("off", "precursor_run"), ("on", "precursor_run_mbr")))
        tot = lambda r: int(r["n_target"]) + int(r["n_entrapment"])
        emit(f"mbr.{eng}.{s}.perrun_on", tot(on), on["_src"])
        emit(f"mbr.{eng}.{s}.perrun_off", tot(off), off["_src"])
        emit(f"mbr.{eng}.{s}.transfers", tot(tr), tr["_src"])
        emit(f"mbr.{eng}.{s}.off_plus_transfers_minus_on", tot(off) + tot(tr) - tot(on), "", "0 = adds up")
        emit(f"mbr.{eng}.{s}.transfers.N_E", tr["n_entrapment"], tr["_src"])
        emit(f"mbr.{eng}.{s}.transfers.lower", pct(est(tr)[2]), tr["_src"])
        a, b = poisson_ci(int(tr["n_entrapment"]))
        emit(f"mbr.{eng}.{s}.transfers.lower_ci95", f"{pct(a / tot(tr))} to {pct(b / tot(tr))}", tr["_src"], "Garwood")
        emit(f"mbr.{eng}.{s}.transfers.combined", pct(est(tr)[3]), tr["_src"])
        emit(f"mbr.{eng}.{s}.perrun_off.combined", pct(est(off)[3]), off["_src"])
        for lev in ("precursor", "peptide", "protein"):
            a_, b_ = C[("DDA", eng, s, "on", "", lev)], C[("DDA", eng, s, "off", "", lev)]
            emit(f"mbr.{eng}.{s}.{lev}.identical_on_off", (a_["n_target"], a_["n_entrapment"]) == (b_["n_target"], b_["n_entrapment"]),
                 f"{a_['_src']}, {b_['_src']}")

# ---- DIA-NN MBR on vs off, entrapment hits
for inst in ("Orbi", "SWATH"):
    for d in SEEDS + ("foreign",):
        for lev in ("precursor", "peptide", "protein"):
            on, off = C[(inst, "diann", d, "on", "", lev)], C[(inst, "diann", d, "off", "", lev)]
            emit(f"diann_mbr.{inst}.{d}.{lev}.N_E_on_vs_off", f"{on['n_entrapment']} vs {off['n_entrapment']}", f"{on['_src']}, {off['_src']}")
            emit(f"diann_mbr.{inst}.{d}.{lev}.N_T_on_vs_off", f"{on['n_target']} vs {off['n_target']}", f"{on['_src']}, {off['_src']}")

# ---- repeats and the first-pass check
same = lambda a, b: all((C[a + (l,)]["n_target"], C[a + (l,)]["n_entrapment"]) == (C[b + (l,)]["n_target"], C[b + (l,)]["n_entrapment"])
                        for l in ("precursor", "peptide", "protein"))
emit("repeat.fragpipe.on.identical", same(("DDA", "fragpipe", "s1", "on", "repeat"), ("DDA", "fragpipe", "s1", "on", "")), "counts_s1_repeat, counts_s1",
     "byte comparison of the result files done separately (identical)")
emit("repeat.fragpipe.off.identical", same(("DDA", "fragpipe", "s1", "off", "repeat"), ("DDA", "fragpipe", "s1", "off", "")), "counts_s1_repeat, counts_s1")
emit("repeat.maxquant.off.identical", same(("DDA", "maxquant", "s1", "off", "repeat"), ("DDA", "maxquant", "s1", "off", "")), "counts_s1_repeat, counts_s1")
emit("repeat.diann.orbi.on.identical", same(("Orbi", "diann", "s1", "on", "repeat"), ("Orbi", "diann", "s1", "on", "")), "counts_s1_repeat, counts_s1")
emit("firstpass_equals_fresh_mbr_off", same(("Orbi", "diann", "s1", "off", "fresh search"), ("Orbi", "diann", "s1", "off", "")), "counts_s1_repeat, counts_s1")

# ---- single-peptide groups, the two-peptide rule and a matched stricter cut
for d in SEEDS + ("foreign",):
    for r in rows(f"single_peptide_{d}.csv"):
        inst, eng, design, mbr, extra = parse(r["search"])
        if extra:
            continue
        tag = f"{inst}.{eng}.{design}.mbr_{mbr}"
        for k in ("n_target_groups", "n_entrapment_groups", "entrapment_1pep", "target_1pep", "entrapment_1pep_razor", "target_1pep_razor",
                  "two_pep_target", "two_pep_entrapment", "stricter_target", "stricter_entrapment", "n_no_global_pep"):
            emit(f"sp.{tag}.{k}", r[k], r["_src"])
        ne, e1 = int(r["n_entrapment_groups"]), int(r["entrapment_1pep"])
        emit(f"sp.{tag}.share_entrapment_1pep", pct(e1 / ne, 0) if ne else "", r["_src"], "entrapment_1pep/n_entrapment_groups")
        emit(f"sp.{tag}.share_target_1pep", pct(int(r["target_1pep"]) / int(r["n_target_groups"]), 1), r["_src"])

for k, v, s, c in out:
    print(f"{k}\t{v}\t{s}\t{c}")
