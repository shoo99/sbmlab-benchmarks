"""How close are the entrapment peptides to the target peptides? (referee point M8)

An entrapment peptide that differs from a target peptide by one residue, or only in residue order, can match the
spectrum of that target peptide almost as well as the target itself. Its identification is then not an independent
random error, and entrapment counts it all the same. This script counts such near neighbours in the database and,
optionally, among the entrapment peptides a search identified.

Peptides: cleavage after K/R (no P rule), 0 missed cleavages, 7-30 aa, I = L (as entrapment_info.json r_peptides).
Classes of an entrapment peptide e (first that applies):
  hamming1      same length as a target peptide and one substitution away from it
  isobaric1     one substitution away where the two residues have the same nominal mass (K/Q, and I/L already merged),
                counted inside hamming1 as well (reported separately)
  anagram       same residues in another order as some target peptide (same mass; the shuffled design makes every
                entrapment peptide an anagram of its own twin by construction)
Usage: python3 near_neighbours.py <target.fasta> <entrapment.fasta> [--identified peptides.txt] [--out out.json]
       --identified: one entrapment peptide sequence per line (for example the entrapment peptides at 1% of a search);
       the classes are counted for those as well.
Standard library only.
"""
import argparse
import json
import re
from pathlib import Path

ISOBARIC = {frozenset("KQ")}


def read_fasta(path):
    out, seq = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if seq:
                    out.append("".join(seq))
                seq = []
            else:
                seq.append(line.strip())
    if seq:
        out.append("".join(seq))
    return out


def peptides(seqs):
    out = set()
    for s in seqs:
        for p in re.split(r"(?<=[KR])", s.replace("I", "L")):
            if 7 <= len(p) <= 30:
                out.add(p)
    return out


def classify(entrap, target):
    wild = {}
    for t in target:
        for i in range(len(t)):
            wild.setdefault(t[:i] + "." + t[i + 1:], []).append(t[i])
    anag = {"".join(sorted(t)) for t in target}
    res = {}
    for e in entrap:
        if e in target:
            res[e] = "equal"
            continue
        h1 = iso = False
        for i in range(len(e)):
            hits = wild.get(e[:i] + "." + e[i + 1:])
            if hits:
                h1 = True
                if any(frozenset((e[i], c)) in ISOBARIC for c in hits):
                    iso = True
        if iso:
            res[e] = "isobaric1"
        elif h1:
            res[e] = "hamming1"
        elif "".join(sorted(e)) in anag:
            res[e] = "anagram"
        else:
            res[e] = "other"
    return res


def tally(cls, keys=None):
    keys = cls.keys() if keys is None else keys
    out = {"n": 0, "equal": 0, "isobaric1": 0, "hamming1": 0, "anagram": 0, "other": 0, "not_in_database": 0}
    for k in keys:
        out["n"] += 1
        out[cls.get(k, "not_in_database")] += 1
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("target")
    ap.add_argument("entrapment")
    ap.add_argument("--identified")
    ap.add_argument("--out")
    a = ap.parse_args()
    target = peptides(read_fasta(a.target))
    entrap = peptides(read_fasta(a.entrapment))
    cls = classify(entrap, target)
    out = {"target_peptides": len(target), "database": tally(cls),
           "note": "isobaric1 = one K/Q substitution (also a hamming1); hamming1 here = other single substitutions"}
    if a.identified:
        ids = {l.strip().replace("I", "L") for l in open(a.identified) if l.strip()}
        out["identified"] = tally(cls, ids)
    print(json.dumps(out, indent=1))
    if a.out:
        Path(a.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
