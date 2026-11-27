"""Writes the small intermediate files that extra_v2.py needs, from the search outputs (not bundled: tens of GB).

Run once on the machine that holds the search outputs; extra_v2.py then reads only bundled repository files.
Output folder: <repo>/v2/results/extra/  (repo = sbmlab-benchmarks/entrapment-fdr-hye)
  lib_sizes.tsv              DIA-NN "Library contains N proteins, and M genes" (libgen.log of each library)
  entrapment_peptides/*.txt  entrapment peptides identified at 1% (one stripped sequence per line), for near_neighbours
  diann_protein_filter.tsv   DIA-NN protein groups at Global.PG.Q.Value <= 0.01: all, without any precursor at
                             Global.Q.Value <= 0.01, and with both filters (target / entrapment)
  mbr_runs.tsv               MaxQuant and FragPipe per-run lists (MBR off, MBR on, transfers): run x precursor pairs and
                             distinct precursors, target / entrapment (extract.py readers; v2 MaxQuant transfer rule)
  fragpipe_match_types.tsv   FragPipe MBR-off per-run pairs by IonQuant match type (MS/MS, MBC)
  fragpipe_protein_union.tsv union of the per-experiment protein.tsv against combined_protein.tsv
  repeats.tsv                file-by-file comparison of the repeated searches with the first runs (FragPipe s1 MBR on
                             and off, MaxQuant s1 MBR off); for psm.tsv the number of rows whose Qvalue differs
  fpdb.tsv                   FragPipe database entries that are neither decoy, target nor entrapment
  single_peptide_extra.csv   single_peptide.py counts for every list (v2 searches and the v1 MaxQuant and FragPipe
                             Arabidopsis searches), plus a two-peptide rule on razor + unique peptides and the matched
                             stricter cut for it
Usage: python3 prepare_extra_v2.py [repo]   (pandas with pyarrow for the DIA-NN reports)
Search output locations are set below (SEARCH_PATHS); they are the ones in v2/results/searches_*.tsv.
"""
import csv
import hashlib
import re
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
sys.path.insert(0, str(REPO))
import extract  # noqa: E402
import single_peptide as sp  # noqa: E402
import pandas as pd  # noqa: E402

OUT = REPO / "v2" / "results" / "extra"
(OUT / "entrapment_peptides").mkdir(parents=True, exist_ok=True)

# ---- search output locations (as in v2/results/searches_*.tsv; v1 Arabidopsis DDA searches on verified raw files)
G = Path("/mnt/g/entrapment-hye/v2")
FPV2 = Path("/home/sysoft/entrapment-hye/v2/fp")
MQV1, FPV1 = Path("/mnt/g/dda-clean/mq"), Path("/home/sysoft/dda-clean/fp")
LIBLOGS = [(d, G / "lib" / d / "libgen.log") for d in ("target", "foreign", "s1", "s2", "s3")] + \
    [("v1_shuffle", Path("/mnt/g/entrapment-hye/shuffle/lib/libgen.log")), ("v1_foreign", Path("/mnt/g/entrapment-hye/lib/libgen.log"))]
DDA = {}   # (engine, design) -> {mbr: folder}
for s in ("s1", "s2", "s3"):
    DDA[("maxquant", s)] = {m: G / "mq" / f"mq_{s}_mbr_{m}/raw/combined/txt" for m in ("on", "off")}
    DDA[("fragpipe", s)] = {m: FPV2 / f"fp_{s}_mbr_{m}" for m in ("on", "off")}
DDA[("maxquant", "foreign")] = {m: MQV1 / f"mq_foreign_mbr_{m}/raw/combined/txt" for m in ("on", "off")}
DDA[("fragpipe", "foreign")] = {m: FPV1 / f"fp_foreign_mbr_{m}" for m in ("on", "off")}
DIANN = {(inst, d, m): G / inst / f"{d}_mbr_on" / f for inst in ("orbi", "swath") for d in ("s1", "s2", "s3", "foreign")
         for m, f in (("on", "report.parquet"), ("off", "report-first-pass.parquet"))}
REPEATS = [("fragpipe_s1_mbr_on", FPV2 / "fp_s1_mbr_on", FPV2 / "fp_s1_mbr_on_repeat"),
           ("fragpipe_s1_mbr_off", FPV2 / "fp_s1_mbr_off", FPV2 / "fp_s1_mbr_off_repeat"),
           ("maxquant_s1_mbr_off", G / "mq/mq_s1_mbr_off/raw/combined/txt", G / "mq/mq_s1_mbr_off_repeat/raw/combined/txt")]
FPDB = Path("/home/sysoft/entrapment-hye/v2/fpdb/s1")
TARGET_FASTA = REPO / "db" / "target.fasta"


def write_tsv(name, header, rows):
    with open(OUT / name, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    print("wrote", name, len(rows), "rows")


def strip(seq):
    return re.sub(r"[^A-Z]", "", re.sub(r"\[[^\]]*\]|\([^()]*(\([^()]*\))?[^()]*\)", "", seq))


# ---- 1. library sizes
rows = []
for d, log in LIBLOGS:
    for i, line in enumerate(log.read_text(errors="replace").splitlines(), start=1):
        m = re.search(r"Library contains (\d+) proteins, and (\d+) genes", line)
        if m:
            rows.append((d, m.group(1), m.group(2), f"{log}:{i}"))
            break
write_tsv("lib_sizes.tsv", ("library", "proteins", "genes", "source"), rows)


# ---- 2. identified entrapment peptides (Arabidopsis), and 3. DIA-NN protein filters
def diann_frame(p):
    d = pd.read_parquet(p, columns=["Stripped.Sequence", "Protein.Ids", "Protein.Group", "Global.Q.Value",
                                    "Global.PG.Q.Value", "Decoy"])
    return d[d["Decoy"].astype(str).isin(["0", "0.0", "False"])]


def cls_of(s):
    return extract.protein_class(extract.split_proteins(s))


filt = []
for (inst, d, m), p in sorted(DIANN.items()):
    df = diann_frame(p)
    if d == "foreign":
        pep = df.sort_values("Global.Q.Value").drop_duplicates("Stripped.Sequence")
        pep = pep[pep["Global.Q.Value"] <= 0.01]
        ent = sorted(pep.loc[pep["Protein.Ids"].map(cls_of) == "entrapment", "Stripped.Sequence"])
        (OUT / "entrapment_peptides" / f"diann_{inst}_foreign_mbr_{m}.txt").write_text("\n".join(ent) + "\n")
    pgq = df.groupby("Protein.Group")["Global.PG.Q.Value"].min()
    groups = set(pgq[pgq <= 0.01].index)
    with_pr = set(df.loc[df["Global.Q.Value"] <= 0.01, "Protein.Group"])
    c = {k: {"target": 0, "entrapment": 0} for k in ("all", "no_global_precursor", "both_filters")}
    for g in groups:
        k = cls_of(g)
        if k not in ("target", "entrapment"):
            continue
        c["all"][k] += 1
        c["both_filters" if g in with_pr else "no_global_precursor"][k] += 1
    filt.append((inst, d, m, *(c[a][b] for a in ("all", "no_global_precursor", "both_filters") for b in ("target", "entrapment")), str(p)))
write_tsv("diann_protein_filter.tsv", ("instrument", "design", "mbr", "all_target", "all_entrapment", "no_global_precursor_target",
                                       "no_global_precursor_entrapment", "both_filters_target", "both_filters_entrapment", "source"), filt)

# DDA identified entrapment peptides (Arabidopsis, MBR off)
for eng, reader in (("maxquant", extract.read_maxquant), ("fragpipe", extract.read_fragpipe)):
    lv = reader(DDA[(eng, "foreign")]["off"])
    ent = sorted(k for k, (q, p) in lv["peptide"].items() if extract.protein_class(p) == "entrapment")
    (OUT / "entrapment_peptides" / f"{eng}_v1_foreign_mbr_off.txt").write_text("\n".join(ent) + "\n")

# ---- 4. MBR per run: pairs and distinct precursors
rows = []
for (eng, d), folders in sorted(DDA.items()):
    reader = extract.read_maxquant if eng == "maxquant" else extract.read_fragpipe
    lv_on, lv_off = reader(folders["on"]), reader(folders["off"])
    for lab, ids in (("perrun_off", lv_off["precursor_run"]), ("perrun_on", lv_on["precursor_run"]),
                     ("transfers", lv_on["precursor_run_mbr"])):
        pairs = {"target": 0, "entrapment": 0}
        dist = {"target": set(), "entrapment": set()}
        for key, (q, prots) in ids.items():
            k = extract.protein_class(prots)
            if k in pairs:
                pairs[k] += 1
                dist[k].add(key[1:])
        rows.append((eng, d, lab, pairs["target"], pairs["entrapment"], len(dist["target"]), len(dist["entrapment"]), str(folders["on" if lab != "perrun_off" else "off"])))
        if lab == "transfers" and d == "foreign":
            ent = sorted({strip(k[0]) for k in dist["entrapment"]})
            (OUT / "entrapment_peptides" / f"{eng}_v1_foreign_transfers.txt").write_text("\n".join(ent) + "\n")
write_tsv("mbr_runs.tsv", ("engine", "design", "list", "pairs_target", "pairs_entrapment", "precursors_target",
                           "precursors_entrapment", "source"), rows)

# ---- 5. FragPipe MBR-off match types, and the protein union
mt, un = [], []
for (eng, d), folders in sorted(DDA.items()):
    if eng != "fragpipe":
        continue
    types = {}
    for r in extract.rows_tsv(folders["off"] / "combined_ion.tsv"):
        for col in (c for c in r if c.endswith(" Match Type")):
            if r[col] in ("MS/MS", "MBR", "MBC"):
                key = (col[:-len(" Match Type")], r.get("Modified Sequence") or r["Peptide Sequence"], r["Charge"])
                types.setdefault(r[col], set()).add(key)
    mt.append((d, len(types.get("MS/MS", ())), len(types.get("MBC", ())), len(types.get("MBR", ())), str(folders["off"])))
    for m in ("on", "off"):
        f = folders[m]
        union = set()
        for pt in sorted(f.rglob("protein.tsv")):
            union |= {r["Protein"] for r in extract.rows_tsv(pt)}
        comb = {r["Protein"] for r in extract.rows_tsv(f / "combined_protein.tsv")}
        un.append((d, m, len(union), len(comb), union == comb, str(f)))
write_tsv("fragpipe_match_types.tsv", ("design", "msms_pairs", "mbc_pairs", "mbr_pairs", "source"), mt)
write_tsv("fragpipe_protein_union.tsv", ("design", "mbr", "union_protein_tsv", "combined_protein_tsv", "equal", "source"), un)

# ---- 6. repeats
rows = []
for lab, a, b in REPEATS:
    for fa in sorted(a.rglob("*")):
        if not fa.is_file() or fa.suffix not in (".tsv", ".txt"):
            continue
        rel = fa.relative_to(a)
        fb = b / rel
        if not fb.exists():
            rows.append((lab, str(rel), "missing_in_repeat", "", "", ""))
            continue
        same = hashlib.md5(fa.read_bytes()).digest() == hashlib.md5(fb.read_bytes()).digest()
        nd, mx, other = "", "", ""
        if not same and fa.name == "psm.tsv":
            ra, rb = list(extract.rows_tsv(fa)), list(extract.rows_tsv(fb))
            nd = mx = 0
            other = len(ra) != len(rb)
            for x, y in zip(ra, rb):
                if x["Qvalue"] != y["Qvalue"]:
                    nd += 1
                    mx = max(mx, abs(float(x["Qvalue"]) - float(y["Qvalue"])))
                if any(x[k] != y[k] for k in x if k != "Qvalue"):
                    other = True
            mx = f"{mx:.2g}"
        rows.append((lab, str(rel), "identical" if same else "different", nd, mx, other))
write_tsv("repeats.tsv", ("search", "file", "status", "psm_rows_qvalue_differs", "psm_max_qvalue_difference",
                          "psm_other_columns_differ"), rows)

# ---- 7. FragPipe database: entries that are not decoy, target or entrapment
fas = sorted(FPDB.glob("*.fas"))[0]
tacc = {l.split("|")[1] for l in open(TARGET_FASTA) if l.startswith(">")}
n_other = sum(1 for l in open(fas) if l.startswith(">") and not l.startswith(">rev_")
              and (l.split("|")[1] if "|" in l else l[1:].split()[0]) not in tacc and "ENTRAP_" not in l.split()[0])
write_tsv("fpdb.tsv", ("database", "entries_not_target_entrapment_or_decoy"), [(str(fas), n_other)])


# ---- 8. single-peptide counts for every list, with a razor + unique two-peptide rule and its matched stricter cut
def razor_compare(groups):
    ranked = []
    for prots, n, nr, rank in groups.values():
        c = extract.protein_class(prots)
        if c in ("target", "entrapment"):
            ranked.append((rank, c, nr))
    rt = sum(1 for _, c, nr in ranked if c == "target" and nr is not None and nr >= 2)
    re_ = sum(1 for _, c, nr in ranked if c == "entrapment" and nr is not None and nr >= 2)
    ranked.sort(key=lambda x: x[0])
    st = se = i = 0
    while i < len(ranked) and st < rt:
        j = i
        while j < len(ranked) and ranked[j][0] == ranked[i][0]:
            st += ranked[j][1] == "target"
            se += ranked[j][1] == "entrapment"
            j += 1
        i = j
    return {"razor_two_pep_target": rt, "razor_two_pep_entrapment": re_, "razor_stricter_target": st, "razor_stricter_entrapment": se}


lists = [("DDA", eng, d, "off", folders["off"]) for (eng, d), folders in sorted(DDA.items())] + \
    [(inst, "diann", d, m, p) for (inst, d, m), p in sorted(DIANN.items())]
cols = ["instrument", "engine", "design", "mbr"] + [c for c in sp.COLUMNS if c not in ("search", "engine", "version", "mbr", "entrapment")] + \
    ["razor_two_pep_target", "razor_two_pep_entrapment", "razor_stricter_target", "razor_stricter_entrapment", "source"]
with open(OUT / "single_peptide_extra.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    for inst, eng, d, m, path in lists:
        g, ng = sp.READ[eng](path)
        row = {"instrument": inst, "engine": eng, "design": d, "mbr": m, **sp.summarise(g, ng), **razor_compare(g), "source": str(path)}
        w.writerow(row)
        print("single_peptide_extra", inst, eng, d, m)
print("done")
