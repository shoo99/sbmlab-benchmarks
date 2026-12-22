#!/bin/bash
# FragDIA normalization check: same search as swath_predlib (pass 1 read from the .fd1 cache beside each mzML), --normalization 0 (none) and 1 (loading only)
# instead of the default 3 (loading + gradient drift + intensity-dependent bias). Waits for run_all.sh so the DDA timing is not disturbed.
while pgrep -f run_all.sh >/dev/null; do sleep 30; done
F=/home/sysoft/fp25-hye/fragpipe-25.0/tools/engines/fragdia/linux/fragdia; G=/mnt/g/fp25-hye
for n in 0 1; do echo "norm $n start $(date +%T)"
 /usr/bin/time -f "norm $n %e s maxrss %M KB" $F --num-threads 24 --spectral-library $G/swath_predlib/fragpipe-predicted-speclib.parquet --output-dir $G/norm$n \
  --protein-database /home/sysoft/fp25-hye/db/hye_sp_rev.fasta --ms1-tol 10.0 --ms2-tol 20.0 --auto-tol --protein-inference 1 --run-precursor-q 0.01 --global-precursor-q 0.01 \
  --run-peptide-q 0.01 --global-peptide-q 0.01 --run-protein-q 0.05 --global-protein-q 0.01 --intensity-mode blend --maxlfq 1 --include-decoys 0 \
  --manifest $G/swath_predlib/fragpipe-files.fp-manifest --msstats 0 --cleavage-block soft --normalization $n two-pass $G/mzml/*.mzML > $G/norm$n.log 2>&1; echo "norm $n end $(date +%T) exit $?"; done
echo ALL DONE
