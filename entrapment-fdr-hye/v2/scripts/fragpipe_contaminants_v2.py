#!/usr/bin/env python3
"""FragPipe with its 46 added contaminant entries excluded (fix list v2c item 7).

FragPipe adds contaminant entries without a prefix, so extract.py counted identifications that map only to them as
targets. This script reads the same FragPipe outputs with extract.read_fragpipe, takes the contaminant accessions
from the FragPipe search database (entries that are neither decoys, entrapment, nor in the target FASTA), and counts
target and entrapment identifications with and without them.
Usage: python3 fragpipe_contaminants_v2.py <fragpipe result folder> <FragPipe .fasta.fas> <target.fasta.gz> [label]
Prints: label, level, n_target, n_entrapment, n_target_no_contam, n_entrapment_no_contam, lower, lower_no_contam
"""
import gzip, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import extract  # noqa: E402

res, fas, tgt = sys.argv[1:4]
label = sys.argv[4] if len(sys.argv) > 4 else Path(res).name
acc = lambda h: h[1:].split()[0].split("|")[1] if h.count("|") >= 2 else h[1:].split()[0]
targets = {acc(l) for l in gzip.open(tgt, "rt") if l.startswith(">")}
contam = set()
for l in open(fas):
    if l.startswith(">") and not l.startswith(">rev_") and "ENTRAP_" not in l:
        a = acc(l)
        if a not in targets:
            contam.add(a)
for l in open(fas):   # FragPipe reports full "sp|ACC|NAME" or bare accessions; keep both forms
    if l.startswith(">") and acc(l) in contam:
        contam.add(l[1:].split()[0])
assert len({a for a in contam if "|" not in a}) == 46, len(contam)

def strip(prots):
    return [p for p in prots if p not in contam and (p.split("|")[1] if p.count("|") >= 2 else p) not in contam]

levels = extract.read_fragpipe(res)
for level in ("precursor", "peptide", "protein"):
    nt = ne = nt2 = ne2 = 0
    for q, prots in levels[level].values():
        c = extract.protein_class(prots)
        nt += c == "target"; ne += c == "entrapment"
        c2 = extract.protein_class(strip(prots))
        nt2 += c2 == "target"; ne2 += c2 == "entrapment"
    print(f"{label}\t{level}\t{nt}\t{ne}\t{nt2}\t{ne2}\t{ne / (nt + ne):.4%}\t{ne2 / (nt2 + ne2):.4%}")
