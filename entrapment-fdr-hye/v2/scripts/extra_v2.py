"""Numbers for the manuscript that are not in numbers_v2.tsv, computed from bundled repository files only.

Reads (repo = sbmlab-benchmarks/entrapment-fdr-hye; argument 1, else the first parent of this script holding v2/results):
  v2/results/counts_*.csv, paired_*.csv            v2 counts (as numbers_v2.py)
  v2/results/extra/*                                small intermediate files written by prepare_extra_v2.py from the
                                                    search outputs (library logs, per-run MBR lists, DIA-NN protein
                                                    filters, repeats, identified entrapment peptides, single-peptide
                                                    counts with the razor rule)
  counts.csv, counts_orbitrap_dia.csv, paired.csv   first-version counts (v1 Arabidopsis MaxQuant and FragPipe searches,
                                                    v1 shuffled design, v1 DIA-NN baselines)
  v2/db/entrapment_foreign.fasta.gz and the target FASTA (v2/db/target.fasta.gz if present, else db/target.fasta)
  git history of the repository (commit 80d0c29^: searches of the damaged first downloads)
Writes key <tab> value <tab> source <tab> calculation to stdout:
  python3 extra_v2.py [repo] > extra_v2.tsv      (standard library only)
Garwood intervals use the same code as numbers_v2.py (imported from it by exec of the function block).
"""
import csv
import gzip
import math
import re
import subprocess
import sys
from pathlib import Path


def find_repo():
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).resolve()
    for p in [Path(__file__).resolve().parent, *Path(__file__).resolve().parents]:
        if (p / "v2" / "results" / "counts_s1.csv").exists():
            return p
    return Path("/home/sysoft/sbmlab-benchmarks/entrapment-fdr-hye")


REPO = find_repo()
sys.path.append(str(REPO))
import near_neighbours as nn  # noqa: E402

RES, EXTRA = REPO / "v2" / "results", REPO / "v2" / "results" / "extra"
out = []


def emit(k, v, src, calc=""):
    out.append((k, v, src, calc))


def rel(p):
    try:
        return str(Path(p).resolve().relative_to(REPO))
    except ValueError:
        return str(p)


def rows(path, delim=","):
    with open(path, newline="") as fh:
        for i, r in enumerate(csv.DictReader(fh, delimiter=delim), start=2):
            r["_src"] = f"{rel(path)}:{i}"
            yield r


def pct(x, d=2):
    return f"{100 * x:.{d}f}%"


# Garwood interval: the function block of numbers_v2.py (next to this script, or in the repository)
for cand in (Path(__file__).resolve().parent / "numbers_v2.py", REPO / "numbers_v2.py", REPO / "v2" / "scripts" / "numbers_v2.py"):
    if cand.exists():
        code = cand.read_text()
        break
ns = {}
exec(compile("import math\n" + code[code.index("# ---- exact Poisson"):code.index("# ---- databases")], str(cand), "exec"), ns)
poisson_ci = ns["poisson_ci"]


def lower_ci(ne, n):
    a, b = poisson_ci(ne)
    return f"{pct(a / n)} to {pct(b / n)}"


def log_comb(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_two_sided(a, n1, b, n2):
    """exact two-sided Fisher test for a/n1 against b/n2 (sum of table probabilities <= that of the observed table)"""
    k = a + b
    lo, hi = max(0, k - n2), min(k, n1)
    lp = {x: log_comb(n1, x) + log_comb(n2, k - x) - log_comb(n1 + n2, k) for x in range(lo, hi + 1)}
    obs = lp[a]
    return sum(math.exp(v) for v in lp.values() if v <= obs + 1e-9)


# ---- library sizes
for r in rows(EXTRA / "lib_sizes.tsv", "\t"):
    emit(f"lib.{r['library']}.proteins", int(r["proteins"]), f"{r['_src']} ({r['source']})")
    emit(f"lib.{r['library']}.genes", int(r["genes"]), f"{r['_src']} ({r['source']})")


# ---- databases: near neighbours and r of the Arabidopsis entrapment
def read_fasta_any(path):
    op = gzip.open if str(path).endswith(".gz") else open
    seqs, cur = [], []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                cur = []
            else:
                cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


TFA = REPO / "v2" / "db" / "target.fasta.gz"
TFA = TFA if TFA.exists() else REPO / "db" / "target.fasta"
FFA = REPO / "v2" / "db" / "entrapment_foreign.fasta.gz"
tseq, fseq = read_fasta_any(TFA), read_fasta_any(FFA)
target, foreign = nn.peptides(tseq), nn.peptides(fseq)
cls = nn.classify(foreign, target)
src_db = f"{rel(TFA)}, {rel(FFA)}"
tdb = nn.tally(cls)
emit("nn.db.target_peptides", len(target), src_db, "near_neighbours.py rule: K/R cleavage without P rule, 0 mc, 7-30 aa, I=L")
emit("nn.db.entrapment_peptides", tdb["n"], src_db)
emit("nn.db.one_substitution", tdb["hamming1"] + tdb["isobaric1"], src_db, "hamming1 + isobaric1")
emit("nn.db.share_one_substitution", pct((tdb["hamming1"] + tdb["isobaric1"]) / tdb["n"], 1), src_db)
for f in sorted((EXTRA / "entrapment_peptides").glob("*.txt")):
    ids = {l.strip().replace("I", "L") for l in open(f) if l.strip()}
    t = nn.tally(cls, ids)
    emit(f"nn.{f.stem}.identified", t["n"], rel(f), "distinct entrapment peptides after I=L")
    emit(f"nn.{f.stem}.one_substitution", t["hamming1"] + t["isobaric1"], rel(f), "one substitution from a target peptide")


def digest(seqs, mc, lo, hi):
    o = set()
    for sq in seqs:
        fr = [x for x in re.split(r"(?<=[KR])", sq.replace("I", "L")) if x]
        for i in range(len(fr)):
            for j in range(i, min(i + mc + 1, len(fr))):
                p = "".join(fr[i:j + 1])
                if lo <= len(p) <= hi:
                    o.add(p)
    return o


for rule, mc, lo, hi in (("0mc_7-30", 0, 7, 30), ("1mc_7-30_diann", 1, 7, 30), ("2mc_7-50_fragpipe", 2, 7, 50)):
    T, E = digest(tseq, mc, lo, hi), digest(fseq, mc, lo, hi)
    emit(f"rforeign.{rule}.r", f"{len(E) / len(T):.4f}", src_db, f"{len(E)} / {len(T)} distinct peptides")
    emit(f"rforeign.{rule}.equal_to_target", len(E & T), src_db)

# ---- DIA-NN protein groups: no precursor at global 1%, and estimates with both filters
R = {}
for d in ("s1", "s2", "s3", "foreign"):
    for r in rows(RES / f"counts_{d}.csv"):
        if r["engine"] == "diann" and r["level"] == "protein" and r["threshold"] == "0.01":
            inst = r["search"].split()[1]
            R[(inst, d, r["mbr"])] = (r, float(r["r"]))
pooled = {}
for r in rows(EXTRA / "diann_protein_filter.tsv", "\t"):
    key = (r["instrument"], r["design"], r["mbr"])
    c, rr = R[key]
    tag = f"{r['instrument']}.{r['design']}.mbr_{r['mbr']}"
    assert (int(r["all_target"]), int(r["all_entrapment"])) == (int(c["n_target"]), int(c["n_entrapment"])), key
    emit(f"noglob.{tag}.target", int(r["no_global_precursor_target"]), r["_src"])
    emit(f"noglob.{tag}.entrapment", int(r["no_global_precursor_entrapment"]), r["_src"])
    nt, ne = int(r["both_filters_target"]), int(r["both_filters_entrapment"])
    n = nt + ne
    a, b = poisson_ci(ne)
    emit(f"doublefilter.{tag}.N_T", nt, r["_src"], "protein group q and at least one precursor at global q <= 0.01")
    emit(f"doublefilter.{tag}.N_E", ne, r["_src"])
    emit(f"doublefilter.{tag}.lower", pct(ne / n), r["_src"], "N_E/(N_T+N_E)")
    emit(f"doublefilter.{tag}.combined", pct(ne * (1 + 1 / rr) / n), r["_src"], f"N_E(1+1/r)/(N_T+N_E), r = {rr}")
    emit(f"doublefilter.{tag}.combined_upper95", pct(b * (1 + 1 / rr) / n), r["_src"], "upper Garwood limit")
    if r["design"] != "foreign":
        p = pooled.setdefault((r["instrument"], r["mbr"]), [0, 0])
        p[0] += ne
        p[1] += n
for (inst, mbr), (ne, n) in sorted(pooled.items()):
    emit(f"doublefilter.pooled.{inst}.mbr_{mbr}.combined", pct(2 * ne / n), "v2/results/extra/diann_protein_filter.tsv", "s1-s3 pooled, r = 1")

# ---- MBR per run: pairs and distinct precursors (v2 seeds; v1 Arabidopsis searches with the v2 transfer rule)
M = {}
for r in rows(EXTRA / "mbr_runs.tsv", "\t"):
    M[(r["engine"], r["design"], r["list"])] = r
for (eng, d, lst), r in sorted(M.items()):
    rr = 0.4065 if d == "foreign" else 1.0
    tag = f"mbrx.{eng}.{d}.{lst}"
    pt, pe, ct, ce = (int(r[k]) for k in ("pairs_target", "pairs_entrapment", "precursors_target", "precursors_entrapment"))
    n = pt + pe
    emit(f"{tag}.pairs_N_E", pe, r["_src"])
    emit(f"{tag}.pairs_all", n, r["_src"], "N_T + N_E")
    emit(f"{tag}.pairs_lower", pct(pe / n), r["_src"])
    emit(f"{tag}.pairs_lower_ci95", lower_ci(pe, n), r["_src"], "Garwood, pairs treated as independent")
    emit(f"{tag}.pairs_combined", pct(pe * (1 + 1 / rr) / n), r["_src"], f"r = {rr}")
    emit(f"{tag}.precursors_N_E", ce, r["_src"], "distinct entrapment precursors")
    emit(f"{tag}.precursors_all", ct + ce, r["_src"], "distinct precursors")
    emit(f"{tag}.precursors_lower", pct(ce / (ct + ce)), r["_src"], "distinct entrapment / distinct precursors")
    emit(f"{tag}.precursors_lower_ci95", lower_ci(ce, ct + ce), r["_src"], "Garwood on distinct precursors")
    emit(f"{tag}.precursors_combined", pct(ce * (1 + 1 / rr) / (ct + ce)), r["_src"], f"r = {rr}")
    emit(f"{tag}.runs_per_precursor_target", f"{pt / ct:.2f}", r["_src"], "pairs / distinct precursors")
    emit(f"{tag}.runs_per_precursor_entrapment", f"{pe / ce:.2f}", r["_src"], "pairs / distinct precursors")
for eng in ("maxquant", "fragpipe"):
    for d in ("s1", "s2", "s3", "foreign"):
        tot = lambda l: int(M[(eng, d, l)]["pairs_target"]) + int(M[(eng, d, l)]["pairs_entrapment"])
        emit(f"mbrx.{eng}.{d}.off_plus_transfers_minus_on", tot("perrun_off") + tot("transfers") - tot("perrun_on"),
             "v2/results/extra/mbr_runs.tsv", "0 = adds up")
for r in rows(EXTRA / "fragpipe_match_types.tsv", "\t"):
    emit(f"fpmatch.{r['design']}.mbr_off.msms_pairs", int(r["msms_pairs"]), r["_src"])
    emit(f"fpmatch.{r['design']}.mbr_off.mbc_pairs", int(r["mbc_pairs"]), r["_src"])
for r in rows(EXTRA / "fragpipe_protein_union.tsv", "\t"):
    emit(f"fpunion.{r['design']}.mbr_{r['mbr']}.equal", r["equal"], r["_src"], "union of protein.tsv = combined_protein.tsv")

# ---- repeats
rep = {}
for r in rows(EXTRA / "repeats.tsv", "\t"):
    x = rep.setdefault(r["search"], {"identical": 0, "different": [], "psm_rows": [], "psm_max": 0.0, "psm_other": False})
    if r["status"] == "identical":
        x["identical"] += 1
    else:
        x["different"].append(r["file"])
        if r["psm_rows_qvalue_differs"] not in ("", None):
            x["psm_rows"].append(int(r["psm_rows_qvalue_differs"]))
            x["psm_max"] = max(x["psm_max"], float(r["psm_max_qvalue_difference"]))
            x["psm_other"] = x["psm_other"] or r["psm_other_columns_differ"] == "True"
for s, x in sorted(rep.items()):
    src = "v2/results/extra/repeats.tsv"
    emit(f"repeat.{s}.files_identical", x["identical"], src)
    emit(f"repeat.{s}.files_different", "; ".join(x["different"]) or "none", src)
    if x["psm_rows"]:
        emit(f"repeat.{s}.psm_rows_qvalue_differs", f"{min(x['psm_rows'])} to {max(x['psm_rows'])} per run", src)
        emit(f"repeat.{s}.psm_max_qvalue_difference", f"{x['psm_max']:.1e}", src)
        emit(f"repeat.{s}.psm_other_columns_differ", x["psm_other"], src)

for r in rows(EXTRA / "fpdb.tsv", "\t"):
    emit("fpdb.s1.entries_not_target_entrapment_or_decoy", int(r["entries_not_target_entrapment_or_decoy"]), r["_src"])

# ---- single-peptide counts for every list, and the razor + unique two-peptide rule with its matched stricter cut
for r in rows(EXTRA / "single_peptide_extra.csv"):
    tag = f"spx.{r['instrument']}.{r['engine']}.{r['design']}.mbr_{r['mbr']}"
    for k in ("n_target_groups", "n_entrapment_groups", "entrapment_1pep", "target_1pep", "entrapment_1pep_razor", "target_1pep_razor",
              "two_pep_target", "two_pep_entrapment", "stricter_target", "stricter_entrapment",
              "razor_two_pep_target", "razor_two_pep_entrapment", "razor_stricter_target", "razor_stricter_entrapment"):
        emit(f"{tag}.{k}", r[k], r["_src"])
    emit(f"{tag}.share_entrapment_1pep", pct(int(r["entrapment_1pep"]) / int(r["n_entrapment_groups"]), 0), r["_src"])
    emit(f"{tag}.share_target_1pep", pct(int(r["target_1pep"]) / int(r["n_target_groups"]), 1), r["_src"])

# ---- first-version files: Arabidopsis DDA intervals, the many-to-one shuffled design, baselines
V1 = {}
for name in ("counts.csv", "counts_orbitrap_dia.csv"):
    for r in rows(REPO / name):
        V1[(r["search"], r["level"], r["threshold"])] = r
for eng, nm in (("maxquant", "MaxQuant"), ("fragpipe", "FragPipe LFQ-MBR")):
    for design, suffix in (("foreign", ""), ("shuffle_v1", " (shuffled entrapment)")):
        r = V1.get((f"{nm}, MBR off{suffix}", "protein", "0.01")) or V1.get((f"{nm}, MBR off{suffix}", "protein", "reported"))
        nt, ne, rr = int(r["n_target"]), int(r["n_entrapment"]), float(r["r"])
        a, b = poisson_ci(ne)
        emit(f"v1.{eng}.{design}.protein.lower_ci95", lower_ci(ne, nt + ne), r["_src"], "Garwood")
        emit(f"v1.{eng}.{design}.protein.combined_upper95", pct(b * (1 + 1 / rr) / (nt + ne)), r["_src"], "upper Garwood limit")
        if design == "shuffle_v1" and eng == "fragpipe":
            s1 = next(x for x in rows(RES / "counts_s1.csv") if x["search"] == "FragPipe s1 MBR off" and x["level"] == "protein")
            v2n = [next(x for x in rows(RES / f"counts_{s}.csv") if x["search"] == f"FragPipe {s} MBR off" and x["level"] == "protein")
                   for s in ("s1", "s2", "s3")]
            pe = sum(int(x["n_entrapment"]) for x in v2n)
            pn = sum(int(x["n_entrapment"]) + int(x["n_target"]) for x in v2n)
            emit("v1.fragpipe.shuffle_v1_vs_s1.fisher_p",
                 f"{fisher_two_sided(ne, nt + ne, int(s1['n_entrapment']), int(s1['n_entrapment']) + int(s1['n_target'])):.2f}",
                 f"{r['_src']}, {s1['_src']}", "two-sided Fisher exact, entrapment groups among all groups")
            emit("v1.fragpipe.shuffle_v1_vs_pooled_v2.fisher_p", f"{fisher_two_sided(ne, nt + ne, pe, pn):.3f}",
                 f"{r['_src']}, v2/results/counts_s1-s3.csv", "two-sided Fisher exact against s1-s3 pooled")
for r in rows(REPO / "counts.csv"):
    if r["engine"] == "fragpipe" and r["level"] == "precursor_run_mbr" and "shuffled" not in r["search"]:
        nt, ne = int(r["n_target"]), int(r["n_entrapment"])
        emit("v1.fragpipe.foreign.transfers.lower_ci95", lower_ci(ne, nt + ne), r["_src"], "Garwood")
    if r["engine"] == "fragpipe" and r["level"] == "precursor_run" and r["mbr"] == "off" and "shuffled" not in r["search"]:
        nt, ne = int(r["n_target"]), int(r["n_entrapment"])
        emit("v1.fragpipe.foreign.perrun_off.lower_ci95", lower_ci(ne, nt + ne), r["_src"], "Garwood")
# 12-01: FragPipe follow-up of the many-to-one design (v2/scripts/run_m2o.sh): make_entrapment.py shuffle 1 --prefix-names,
# seeds 5 (same sequences as the v1 many-to-one database), 6 and 7; MBR off. Protein groups as reported.
M2O = {r["search"][-2]: r for r in rows(RES / "counts_m2o.csv") if r["level"] == "protein"}
M2P = {r["search"][-2]: r for r in rows(RES / "paired_m2o.csv") if r["level"] == "protein"}
v1fp = {r["level"]: r for r in rows(REPO / "counts.csv") if r["search"] == "FragPipe LFQ-MBR, MBR off (shuffled entrapment)"}
m2all = {}
for r in rows(RES / "counts_m2o.csv"):
    m2all.setdefault(r["search"][-2], {})[r["level"]] = r
same = sum(m2all["5"][lv][c] == v1fp[lv][c] for lv in ("precursor", "peptide", "protein", "precursor_run")
           for c in ("n_target", "n_entrapment"))
emit("m2o.p5_vs_v1_unprefixed.values_identical", f"{same} of 8", "v2/results/counts_m2o.csv, counts.csv",
     "N_T and N_E, precursor, peptide, protein, per run: prefixed names (seed 5) against the v1 unprefixed search")
for s, r in sorted(M2O.items()):
    nt, ne, rr = int(r["n_target"]), int(r["n_entrapment"]), float(r["r"])
    a, b = poisson_ci(ne)
    tag = f"m2o.fragpipe.seed{s}.protein"
    emit(f"{tag}.N_E", ne, r["_src"]); emit(f"{tag}.N", nt + ne, r["_src"], "N_T + N_E")
    emit(f"{tag}.lower", pct(ne / (nt + ne)), r["_src"], "N_E/(N_T+N_E)")
    emit(f"{tag}.lower_ci95", lower_ci(ne, nt + ne), r["_src"], "Garwood")
    emit(f"{tag}.combined", pct(ne * (1 + 1 / rr) / (nt + ne)), r["_src"], "N_E(1+1/r)/(N_T+N_E)")
    emit(f"{tag}.combined_upper95", pct(b * (1 + 1 / rr) / (nt + ne)), r["_src"], "upper Garwood limit")
    emit(f"{tag}.paired", pct(float(M2P[s]["fdp_paired"])), M2P[s]["_src"], "paired.py")
pe = sum(int(r["n_entrapment"]) for r in M2O.values()); pn = sum(int(r["n_entrapment"]) + int(r["n_target"]) for r in M2O.values())
a, b = poisson_ci(pe)
emit("m2o.fragpipe.pooled.protein.lower", f"{pct(pe / pn)} ({pe} / {pn})", "v2/results/counts_m2o.csv", "seeds 5 to 7 summed")
emit("m2o.fragpipe.pooled.protein.lower_ci95", lower_ci(pe, pn), "v2/results/counts_m2o.csv", "Garwood")
rp = float(next(iter(M2O.values()))["r"])
emit("m2o.fragpipe.pooled.protein.combined", pct(pe * (1 + 1 / rp) / pn), "v2/results/counts_m2o.csv", "pooled N_E(1+1/r)/pooled N")
emit("m2o.fragpipe.pooled.protein.combined_upper95", pct(b * (1 + 1 / rp) / pn), "v2/results/counts_m2o.csv", "upper Garwood limit")
pnum = sum(int(r["n_entrapment"]) + int(r["n_E_ge_s_gt_T"]) + 2 * int(r["n_E_gt_T_ge_s"]) for r in M2P.values())
emit("m2o.fragpipe.pooled.protein.paired", pct(pnum / pn), "v2/results/paired_m2o.csv", "pooled numerator / pooled N")
x2 = sum((int(r["n_entrapment"]) - (int(r["n_entrapment"]) + int(r["n_target"])) * pe / pn) ** 2
         / ((int(r["n_entrapment"]) + int(r["n_target"])) * pe / pn * (1 - pe / pn)) for r in M2O.values())
emit("m2o.fragpipe.chi2_seeds", f"{x2:.2f}", "v2/results/counts_m2o.csv", "Pearson chi-square, 3 seeds, 2 df")
emit("m2o.fragpipe.chi2_seeds_p", f"{math.exp(-x2 / 2):.2f}", "v2/results/counts_m2o.csv", "p = exp(-chi2/2) (2 df)")
v2n = {s: next(x for x in rows(RES / f"counts_{s}.csv") if x["search"] == f"FragPipe {s} MBR off" and x["level"] == "protein")
       for s in ("s1", "s2", "s3")}
fe = sum(int(x["n_entrapment"]) for x in v2n.values()); fn = sum(int(x["n_entrapment"]) + int(x["n_target"]) for x in v2n.values())
emit("m2o.fragpipe.pooled_vs_fdrbench_pooled.fisher_p", f"{fisher_two_sided(pe, pn, fe, fn):.4f}",
     "v2/results/counts_m2o.csv, v2/results/counts_s1-s3.csv", "two-sided Fisher exact; seeds share spectra, so not independent")
ps = [fisher_two_sided(int(r["n_entrapment"]), int(r["n_entrapment"]) + int(r["n_target"]), int(x["n_entrapment"]),
                       int(x["n_entrapment"]) + int(x["n_target"])) for r in M2O.values() for x in v2n.values()]
emit("m2o.fragpipe.seed_vs_seed.fisher_p_range", f"{min(ps):.3f} to {max(ps):.2f}", "v2/results/counts_m2o.csv, v2/results/counts_s1-s3.csv",
     "each many-to-one seed against each FDRBench seed, two-sided Fisher exact")
# what the larger peptide r of the many-to-one design (1.0425 against 1.000) would explain if false hits scaled with it
emit("m2o.fragpipe.fdrbench_pooled_scaled_by_r", pct(fe * 1.0425 / fn), "v2/results/counts_s1-s3.csv",
     "pooled FDRBench lower bound times 1.0425")
# Arabidopsis protein r sensitivity: the combined estimate with the peptide r instead of the protein r
for d_file, keys in ((RES / "counts_foreign.csv", None), (REPO / "counts.csv", ("MaxQuant, MBR off", "FragPipe LFQ-MBR, MBR off"))):
    for r in rows(d_file):
        if r["level"] != "protein" or r["threshold"] not in ("0.01", "reported"):
            continue
        if keys is not None and r["search"] not in keys:
            continue
        nt, ne = int(r["n_target"]), int(r["n_entrapment"])
        emit(f"rsens.{r['search'].replace(' ', '_').replace(',', '')}.combined_with_peptide_r", pct(ne * (1 + 1 / 0.4065) / (nt + ne)),
             r["_src"], "r = 0.4065 (peptides) instead of 0.4596 (proteins)")
# v1 against v2, DIA-NN Arabidopsis counts and the DIA-NN target-only baselines
v1map = {("swath", "on"): "DIA-NN library-free, MBR on", ("swath", "off"): "DIA-NN library-free, MBR off",
         ("orbi", "on"): "DIA-NN Orbitrap DIA, MBR on", ("orbi", "off"): "DIA-NN Orbitrap DIA, MBR off"}
nd = ndiff = nb = nbdiff = 0
for r in rows(RES / "counts_foreign.csv"):
    if r["threshold"] != "0.01" or r["engine"] != "diann":
        continue
    inst = r["search"].split()[1]
    o = V1[(v1map[(inst, r["mbr"])], r["level"], "0.01")]
    for col in ("n_target", "n_entrapment"):
        nd += 1
        ndiff += o[col] != r[col]
    nb += 1
    nbdiff += o["n_baseline_target"] != r["n_baseline_target"]
emit("v1v2.diann_foreign.values_compared", nd, "counts.csv, counts_orbitrap_dia.csv, v2/results/counts_foreign.csv", "N_T and N_E, 4 levels x 2 instruments x MBR on/off")
emit("v1v2.diann_foreign.values_different", ndiff, "counts.csv, counts_orbitrap_dia.csv, v2/results/counts_foreign.csv")
emit("v1v2.diann_baselines.values_compared", nb, "same files", "target-only baseline counts (n_baseline_target)")
emit("v1v2.diann_baselines.values_different", nbdiff, "same files")
# 11-30: MaxQuant and FragPipe re-searched against the prefixed Arabidopsis database; compare with the v1 unprefixed searches.
# Levels precursor, peptide, protein (experiment-wide) and precursor_run (per run); MBR transfers are compared in mbrx.* below
# (v1 counts.csv used the earlier transfer definition, so its precursor_run_mbr rows are not comparable).
ddamap = {("maxquant", "on"): "MaxQuant, MBR on", ("maxquant", "off"): "MaxQuant, MBR off",
          ("fragpipe", "on"): "FragPipe LFQ-MBR, MBR on", ("fragpipe", "off"): "FragPipe LFQ-MBR, MBR off"}
ndd = nddiff = 0
for r in rows(RES / "counts_foreign.csv"):
    if r["engine"] not in ("maxquant", "fragpipe") or r["level"] not in ("precursor", "peptide", "protein", "precursor_run"):
        continue
    o = V1.get((ddamap[(r["engine"], r["mbr"])], r["level"], r["threshold"]))
    if o is None:
        continue
    for col in ("n_target", "n_entrapment", "n_baseline_target"):
        ndd += 1
        nddiff += o[col] != r[col]
emit("v1v2.dda_foreign.values_compared", ndd, "counts.csv, v2/results/counts_foreign.csv", "N_T, N_E and target-only N_T; precursor, peptide, protein, per run; MaxQuant and FragPipe, MBR on/off")
emit("v1v2.dda_foreign.values_different", nddiff, "counts.csv, v2/results/counts_foreign.csv")


# ---- damaged first downloads (commit 80d0c29^)
def git_csv(name):
    txt = subprocess.run(["git", "-C", str(REPO), "show", f"80d0c29^:entrapment-fdr-hye/{name}"], capture_output=True,
                         text=True, check=True).stdout
    return list(csv.DictReader(txt.splitlines()))


for i, r in enumerate(git_csv("counts.csv"), start=2):
    if r["engine"] == "diann" and r["level"] == "protein" and r["threshold"] == "0.01" and "shuffled" not in r["search"]:
        nt, ne, rr = int(r["n_target"]), int(r["n_entrapment"]), float(r["r"])
        emit(f"damaged.diann_swath.foreign.mbr_{r['mbr']}.protein.combined", pct(ne * (1 + 1 / rr) / (nt + ne)),
             f"git 80d0c29^:entrapment-fdr-hye/counts.csv:{i}", "N_E(1+1/r)/(N_T+N_E)")
for i, r in enumerate(git_csv("paired.csv"), start=2):
    if r["level"] == "protein" and r["mbr"] == "off" and r["engine"] in ("diann", "maxquant"):
        emit(f"damaged.{r['engine']}{'_swath' if r['engine'] == 'diann' else ''}.shuffle_v1.mbr_off.protein.paired",
             pct(float(r["fdp_paired"])), f"git 80d0c29^:entrapment-fdr-hye/paired.csv:{i}", "fdp_paired column")

# verified-file values for the same lists (current bundled first-version files) and the change from the damaged files
cur = {}
for r in rows(REPO / "counts.csv"):
    if r["engine"] == "diann" and r["level"] == "protein" and r["threshold"] == "0.01" and "shuffled" not in r["search"]:
        nt, ne, rr = int(r["n_target"]), int(r["n_entrapment"]), float(r["r"])
        cur[f"damaged.diann_swath.foreign.mbr_{r['mbr']}.protein.combined"] = (ne * (1 + 1 / rr) / (nt + ne), r["_src"])
for r in rows(REPO / "paired.csv"):
    if r["level"] == "protein" and r["mbr"] == "off" and r["engine"] in ("diann", "maxquant"):
        cur[f"damaged.{r['engine']}{'_swath' if r['engine'] == 'diann' else ''}.shuffle_v1.mbr_off.protein.paired"] = (float(r["fdp_paired"]), r["_src"])
for k, v, src, c in list(out):
    if k.startswith("damaged.") and k in cur:
        val, s2 = cur[k]
        emit(k.replace("damaged.", "verified."), pct(val), s2, "same list on the verified raw files")
        emit(k.replace("damaged.", "damage_shift."), f"{abs(100 * val - float(v.rstrip('%'))):.2f}", f"{src}; {s2}",
             "absolute difference in percentage points of the two rounded values")
f = 1 + 1 / 0.4596
emit("arabidopsis.protein.combined_over_lower", f"{f:.2f}", "v2/db/entrapment_info_foreign.json (r_proteins 0.4596)", "1 + 1/r")
emit("arabidopsis.protein.lower_threshold_for_combined_1pct", pct(0.01 / f), "same", "1% / (1 + 1/r)")

print("# extra_v2.tsv, written by extra_v2.py from bundled repository files (intermediates in v2/results/extra/ come from")
print("# prepare_extra_v2.py). Command: python3 extra_v2.py [path to entrapment-fdr-hye] > extra_v2.tsv")
print(f"# repository: {REPO}; target FASTA: {rel(TFA)}")
print("# columns: key, value, source, calculation")
for k, v, s, c in out:
    print(f"{k}\t{v}\t{s}\t{c}")
