#!/bin/bash
# extract (Global and Lib q), score, paired, single_peptide for every v2 manifest
cd /home/sysoft/entrapment-hye/v2/final
B=/home/sysoft/sbmlab-benchmarks/entrapment-fdr-hye; PY=/home/sysoft/entrapment-hye/.venv/bin/python
for n in s1 s2 s3 foreign s1_repeat; do
  e=$n; [ $n = s1_repeat ] && e=s1
  (
  $PY $B/extract.py searches_$n.tsv --out counts_$n.csv > extract_$n.log 2>&1
  mkdir -p sc_$n; $PY $B/score.py counts_$n.csv sc_$n > score_$n.out 2>&1
  if [ $n != foreign ]; then
    $PY $B/paired.py /home/sysoft/fp-hye/db/hye_sp.fasta /mnt/g/entrapment-hye/v2/db/$e/entrapment.fasta searches_$n.tsv --out paired_$n.csv > paired_$n.out 2>&1
    $PY $B/paired.py /home/sysoft/fp-hye/db/hye_sp.fasta /mnt/g/entrapment-hye/v2/db/$e/entrapment.fasta searches_$n.tsv --out paired_lib_$n.csv --diann-q lib > paired_lib_$n.out 2>&1
  fi
  $PY $B/extract.py searches_$n.tsv --out counts_lib_$n.csv --diann-q lib > extract_lib_$n.log 2>&1
  $PY $B/single_peptide.py searches_$n.tsv --out single_peptide_$n.csv > single_peptide_$n.out 2>&1
  echo "$n done $(date +%T)"
  ) &
done
wait
echo ALL DONE
