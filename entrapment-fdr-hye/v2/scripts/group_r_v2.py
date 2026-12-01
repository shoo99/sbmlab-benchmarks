#!/usr/bin/env python3
"""Protein-group level r for the FDRBench databases (fix list v2c item 5).

Peptide r = 1 does not by itself make the number of *groups* equal: targets sharing peptides
collapse into one group. This script digests the target and entrapment FASTA of each seed
(fully cleaved after K or R, 7-30 residues, I = L, as in the manuscript), links proteins that
share a peptide, and counts for each side
  - proteins with at least one peptide,
  - indistinguishable sets (identical peptide sets), and
  - connected components (proteins linked through shared peptides),
then reports entrapment / target for each count. Standard library only.
Usage: python3 group_r_v2.py [db folder]  (default: ../db next to this script)
"""
import gzip, os, re, sys
from collections import defaultdict

DB = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "db")

def read(path):
    seqs, name, buf = {}, None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs

def peptides(seq):
    out = set()
    for p in re.findall(r".*?[KR]|.+$", seq):
        if 7 <= len(p) <= 30:
            out.add(p.replace("I", "L"))
    return out

def counts(prots):
    pep2p = defaultdict(list)
    psets = {}
    for acc, seq in prots.items():
        ps = frozenset(peptides(seq))
        if ps:
            psets[acc] = ps
            for p in ps:
                pep2p[p].append(acc)
    parent = {a: a for a in psets}
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for accs in pep2p.values():
        r0 = find(accs[0])
        for b in accs[1:]:
            rb = find(b)
            if rb != r0:
                parent[rb] = r0
    comps = len({find(a) for a in psets})
    return len(psets), len(set(psets.values())), comps

print("set\tside\tproteins_with_peptide\tindistinguishable_sets\tcomponents")
for seed in ("s1", "s2", "s3"):
    allp = read(os.path.join(DB, f"entrapment_{seed}.fasta.gz"))
    tgt = {a: s for a, s in allp.items() if "ENTRAP_" not in a}
    ent = {a: s for a, s in allp.items() if "ENTRAP_" in a}
    if not tgt:
        tgt = read(os.path.join(DB, "target.fasta.gz"))
    ct, ce = counts(tgt), counts(ent)
    print(f"{seed}\ttarget\t" + "\t".join(map(str, ct)))
    print(f"{seed}\tentrapment\t" + "\t".join(map(str, ce)))
    print(f"{seed}\tr (E/T)\t" + "\t".join(f"{e / t:.4f}" for e, t in zip(ce, ct)))
