#!/bin/bash
# DIA-NN 2.7.0 normalization check on the same six verified SWATH runs (answers github.com/vdemichev/DiaNN/discussions/2091).
# Same command as diann-2.7-hye/search270.sh (MBR, --rt-profiling) but reusing its first-pass .quant files (--use-quant), so only the
# normalization differs: default (RT-dependent + global), --no-rt-norm (global only), --no-norm (none). Waits for the FragDIA reruns.
while pgrep -f norm_variants.sh >/dev/null; do sleep 60; done
G=/mnt/g/diann-clean; GW='G:\diann-clean'; D27=/mnt/c/DIA-NN/2.7.0/diann.exe
cd "$G" || exit 1
F=""; for r in raw/*.wiff; do F="$F --f $GW\\raw\\$(basename "$r")"; done
log() { echo "[$(date '+%F %T')] $*"; }
run() { local out=$1; shift; mkdir -p "$out"; log "start $out"
  /usr/bin/time -v $D27 $F --lib 'C:\diann-hye\v270\lib\hye.predicted.speclib' --fasta 'C:\diann-hye\hye_sp.fasta' --temp "$GW\\quant_v270" --threads 24 --verbose 1 \
    --qvalue 0.01 --matrices --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M --reanalyse --rt-profiling --use-quant "$@" --out "$GW\\${out//\//\\}\\report.parquet" > "$out/diann.log" 2>&1
  local rc=$?; log "end $out exit $rc"
  if [ $rc != 0 ] || ! grep -q "^6 files will be processed" "$out/diann.log" || grep -q "^ERROR" "$out/diann.log" || [ ! -s "$out/report.parquet" ]; then log "FAILED $out"; exit 1; fi; }
run norm270/default
run norm270/no_rt_norm --no-rt-norm
run norm270/no_norm --no-norm
log ALL DONE
