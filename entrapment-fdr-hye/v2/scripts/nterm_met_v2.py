#!/usr/bin/env python3
"""Share of identified peptides that are protein N-terminal peptides after initiator-methionine removal
(fix list v2c item 8).

FDRBench 1.1.1 shuffles the protein N-terminal residue, so far fewer entrapment proteins (6,926 to 7,195 per seed)
than targets (31,615) start with methionine. MaxQuant and FragPipe also search the peptide that starts after a
removed N-terminal methionine; that extra search space is smaller on the entrapment side. This script counts, at the
reported 1% peptide level, target and entrapment peptides that start at protein position 2 after an M.
MaxQuant: peptides.txt (Start position, Amino acid before). FragPipe: peptide.tsv per experiment (Start,
Prev AA), union over experiments.
Usage: python3 nterm_met_v2.py maxquant <combined/txt> | fragpipe <result folder>   [label]
Prints: label, engine, n_target, n_target_met_removed, n_entrapment, n_entrapment_met_removed
"""
import csv, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import extract  # noqa: E402
csv.field_size_limit(sys.maxsize)

eng, path = sys.argv[1], Path(sys.argv[2])
label = sys.argv[3] if len(sys.argv) > 3 else path.name
peps = {}
if eng == "maxquant":
    for r in csv.DictReader(open(path / "peptides.txt"), delimiter="\t"):
        if r.get("Reverse") == "+" or r.get("Potential contaminant") == "+":
            continue
        clip = r.get("Amino acid before") == "M" and r.get("Start position") == "2"
        peps[r["Sequence"]] = (extract.split_proteins(r["Proteins"]), clip)
else:
    for f in sorted(path.rglob("peptide.tsv")):
        for r in csv.DictReader(open(f), delimiter="\t"):
            clip = r.get("Prev AA") == "M" and (r.get("Start") or r.get("Protein Start")) == "2"
            prots = [r["Protein"]] + extract.split_proteins(r.get("Mapped Proteins", ""))
            old = peps.get(r["Peptide"])
            peps[r["Peptide"]] = (prots, clip or (old[1] if old else False))
nt = ntc = ne = nec = 0
for prots, clip in peps.values():
    c = extract.protein_class(prots)
    if c == "target":
        nt += 1; ntc += clip
    elif c == "entrapment":
        ne += 1; nec += clip
print(f"{label}\t{eng}\t{nt}\t{ntc}\t{ne}\t{nec}")
