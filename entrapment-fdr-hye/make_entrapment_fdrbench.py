"""Shuffled entrapment database built with FDRBench (Wen et al. 2025), one entrapment twin per target peptide.

Replaces `make_entrapment.py shuffle`, which shuffled every protein copy independently: a tryptic peptide shared by k
target proteins got k different shuffled versions (r = 1.04 instead of 1, and the paired estimator assumes 1:1).
FDRBench (-level protein, without -a) keeps one shuffled version per target peptide sequence and uses it in every protein
that contains that peptide, so shared target peptides stay shared in the entrapment proteins.

What this script does:
  1. runs FDRBench 1.1.1 (the current release):  -level protein -I2L -diann -uniprot -fix_nc c -check -fold 1 -seed <seed>
     (trypsin without the P rule, as all three search engines here; the C-terminal K/R of every peptide stays in place,
     so no cleavage site moves. Release 1.1.1 has no -fix_protein_nc, so the protein N-terminal residue is shuffled
     with the rest of the first peptide; entrapment_info.json counts how many entrapment proteins still start with M.)
  2. takes only the entrapment proteins from its output. FDRBench writes the targets with I replaced by L; the search
     database keeps the original target sequences (byte-identical to the target-only searches), followed by the
     entrapment proteins. Checks that each FDRBench target equals the original target after I -> L.
  3. renames the entrapment headers so nothing is shared with the target: accession ENTRAP_<acc>, entry name
     ENTRAP_<name>, gene ENTRAP_<gene> (FDRBench's own suffix _p_target is removed). DIA-NN groups by gene and protein
     names; with the old headers an entrapment protein carried its target's gene name.
  4. checks the pairing: every target peptide (cleavage after K/R, I = L) and its twin are digested at the same
     positions; counts target peptides with more than one twin, twins that equal a target peptide, and r for several
     digestion rules (0 missed cleavages 7-30 aa; 1 missed cleavage 7-30 aa as DIA-NN; 2 missed cleavages 7-50 aa as
     FragPipe).
Output in --out: entrapment.fasta, target_plus_entrapment.fasta, entrapment_info.json, fdrbench.log, md5.txt
Usage: python3 make_entrapment_fdrbench.py <target.fasta> --jar fdrbench-1.1.1.jar --seed N --out DIR [--java java]
Standard library only (plus Java 11+ for FDRBench).
"""
import argparse
import hashlib
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path

PREFIX = "ENTRAP_"
SUFFIX = "_p_target"


def read_fasta(path):
    out, header, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    out.append((header, "".join(seq)))
                header, seq = line[1:], []
            elif line:
                seq.append(line.strip())
    if header is not None:
        out.append((header, "".join(seq)))
    return out


def write_fasta(path, records):
    with open(path, "w") as fh:
        for h, s in records:
            fh.write(f">{h}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")


def accession(h):
    return h.split("|")[1] if h.startswith(("sp|", "tr|")) else h.split()[0]


def pieces(seq):
    """Cleavage after every K/R (no P rule): the enzyme of all three engines here and of FDRBench -enzyme 2."""
    return [p for p in re.split(r"(?<=[KR])", seq) if p]


def digest(seq, max_mc, lo, hi):
    ps = pieces(seq.replace("I", "L"))
    out = set()
    for i in range(len(ps)):
        s = ""
        for j in range(i, min(i + max_mc + 1, len(ps))):
            s += ps[j]
            if lo <= len(s) <= hi:
                out.add(s)
    return out


def entrap_header(h):
    """sp|P12345_p_target|NAME_HUMAN_p_target desc GN=ABC_p_target ... -> sp|ENTRAP_P12345|ENTRAP_NAME_HUMAN desc
    GN=ENTRAP_ABC ...; FDRBench's _i<n> suffix for duplicated accessions is kept."""
    m = re.match(r"^(sp|tr)\|([^|]+)\|(\S+)(.*)$", h)
    if not m:
        raise ValueError(f"unexpected header: {h}")
    db, acc, name, rest = m.groups()
    acc, name = acc.replace(SUFFIX, ""), name.replace(SUFFIX, "")
    rest = re.sub(r" GN=(\S+)", lambda g: " GN=" + PREFIX + g.group(1).replace(SUFFIX, ""), rest)
    rest = rest.replace(SUFFIX, "")
    return f"{db}|{PREFIX}{acc}|{PREFIX}{name}{rest}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("target")
    ap.add_argument("--jar", required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    raw = out / "fdrbench_out.fasta"
    cmd = [a.java, "-Xmx16g", "-jar", a.jar, "-level", "protein", "-db", str(Path(a.target).resolve()), "-o", str(raw),
           "-I2L", "-diann", "-uniprot", "-fix_nc", "c", "-check", "-fold", "1",
           "-seed", str(a.seed)]
    with open(out / "fdrbench.log", "w") as log:
        log.write("command: " + " ".join(cmd) + "\n")
        log.flush()
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)

    targets = read_fasta(a.target)
    fb = read_fasta(raw)
    fb_target, fb_entrap = {}, {}
    for h, s in fb:
        acc = accession(h)
        if SUFFIX in acc:
            key = acc.replace(SUFFIX, "")
            assert key not in fb_entrap, f"two entrapment proteins for {key}"
            fb_entrap[key] = (h, s)
        else:
            assert acc not in fb_target, f"duplicate target accession {acc}"
            fb_target[acc] = s
    entrap = []
    for h, s in targets:
        acc = accession(h)
        assert fb_target[acc] == s.replace("I", "L"), f"FDRBench target differs from the original after I->L: {acc}"
        eh, es = fb_entrap[acc]
        assert len(es) == len(s), f"length differs: {acc}"
        entrap.append((entrap_header(eh), es))
    assert len(entrap) == len(targets) == len(fb_entrap)

    # pairing check on the cleavage pieces (positions are identical because K/R stay in place)
    twins = defaultdict(set)      # target piece -> entrapment pieces
    sources = defaultdict(set)    # entrapment piece -> target pieces
    for (_, t), (_, e) in zip(targets, entrap):
        tp, ep = pieces(t.replace("I", "L")), pieces(e)
        assert [len(x) for x in tp] == [len(x) for x in ep], "piece boundaries moved"
        for x, y in zip(tp, ep):
            if 7 <= len(x) <= 30:
                twins[x].add(y)
                sources[y].add(x)
    rules = {"0mc_7-30": (0, 7, 30), "1mc_7-30_diann": (1, 7, 30), "2mc_7-50_fragpipe": (2, 7, 50)}
    r = {}
    for name, (mc, lo, hi) in rules.items():
        tset, eset = set(), set()
        for _, t in targets:
            tset |= digest(t, mc, lo, hi)
        for _, e in entrap:
            eset |= digest(e, mc, lo, hi)
        r[name] = {"target_peptides": len(tset), "entrapment_peptides": len(eset),
                   "entrapment_equal_to_target": len(eset & tset), "r": round(len(eset) / len(tset), 4)}
    names = [h.split()[0].split("|")[2] for h, _ in entrap]
    genes = [m.group(1) for h, _ in entrap for m in [re.search(r" GN=(\S+)", h)] if m]
    info = {"mode": "shuffle (FDRBench 1.1.1, protein level, one twin per target peptide)", "seed": a.seed,
            "fdrbench_command": " ".join(cmd[3:]),
            "target_proteins": len(targets), "entrapment_proteins": len(entrap), "dropped_proteins": 0,
            "target_peptides_0mc_7-30": len(twins),
            "target_peptides_with_more_than_one_twin": sum(len(v) > 1 for v in twins.values()),
            "entrapment_peptides_with_more_than_one_target": sum(len(v) > 1 for v in sources.values()),
            "twins_equal_to_their_target": sum(x in v for x, v in twins.items()),
            "r_by_digestion": r,
            "r_peptides": r["0mc_7-30"]["r"],
            "r_proteins": round(len(entrap) / len(targets), 4),
            "targets_starting_with_M": sum(t.startswith("M") for _, t in targets),
            "entrapment_starting_with_M": sum(e.startswith("M") for _, e in entrap),
            "entrapment_names_not_prefixed": sum(not n.startswith(PREFIX) for n in names),
            "entrapment_genes_not_prefixed": sum(not g.startswith(PREFIX) for g in genes),
            "peptide_rule": "cleavage after K/R (no P rule), I = L; r for the rules in r_by_digestion"}
    write_fasta(out / "entrapment.fasta", entrap)
    write_fasta(out / "target_plus_entrapment.fasta", targets + entrap)
    raw.unlink()
    (out / "entrapment_info.json").write_text(json.dumps(info, indent=1) + "\n")
    with open(out / "md5.txt", "w") as fh:
        for f in ("entrapment.fasta", "target_plus_entrapment.fasta"):
            fh.write(f"{hashlib.md5((out / f).read_bytes()).hexdigest()}  {f}\n")
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
