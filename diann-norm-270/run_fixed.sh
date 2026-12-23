#!/bin/bash
# Check: reuse the first-pass .quant files, but fix the mass accuracy/window to the values the full run chose in its first pass
# (14 ppm MS2, 10 ppm MS1, window 9; see ../diann-2.7-hye/report.log.txt). Default normalization.
G=/mnt/g/diann-clean; GW='G:\diann-clean'; D27=/mnt/c/DIA-NN/2.7.0/diann.exe
cd "$G" || exit 1
F=""; for r in raw/*.wiff; do F="$F --f $GW\\raw\\$(basename "$r")"; done
out=norm270/default_fixed14; mkdir -p "$out"; echo "[$(date '+%F %T')] start $out"
/usr/bin/time -v $D27 $F --lib 'C:\diann-hye\v270\lib\hye.predicted.speclib' --fasta 'C:\diann-hye\hye_sp.fasta' --temp "$GW\\quant_v270" --threads 24 --verbose 1 \
  --qvalue 0.01 --matrices --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M --reanalyse --rt-profiling --use-quant \
  --mass-acc 14 --mass-acc-ms1 10 --window 9 --out "$GW\\norm270\\default_fixed14\\report.parquet" > "$out/diann.log" 2>&1
rc=$?; echo "[$(date '+%F %T')] end $out exit $rc"
if [ $rc != 0 ] || ! grep -q "^6 files will be processed" "$out/diann.log" || grep -q "^ERROR" "$out/diann.log" || [ ! -s "$out/report.parquet" ]; then echo FAILED; exit 1; fi
