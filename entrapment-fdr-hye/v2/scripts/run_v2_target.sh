#!/bin/bash
# Target-only DIA-NN baselines with exactly the entrapment-search settings (user request 11-25): new predicted library
# from hye_sp.fasta with the same flags, then Orbitrap DIA and SWATH, MBR on (--reanalyse; first pass = MBR off).
# The earlier baselines (diann-hye out; orbi_aif target_mbr_on with the diann-hye library) used other settings/library.
# Starts after run_v2.sh's DIA-NN chain so the two do not compete.
set -u
W=/home/sysoft/entrapment-hye/v2
G=/mnt/g/entrapment-hye/v2
GW='G:\entrapment-hye\v2'
log() { echo "== $(date '+%F %T') $*"; }
until grep -q "DIA-NN chain done" "$W/diann.chain.log"; do sleep 120; done
D=/mnt/c/DIA-NN/2.3.2/diann.exe
E="--threads 24 --verbose 1 --qvalue 0.01 --matrices --cut K*,R* --missed-cleavages 1 --min-pep-len 7 --max-pep-len 30 --min-pr-charge 2 --max-pr-charge 4 --min-pr-mz 300 --max-pr-mz 1800 --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M --rt-profiling"
FS=""; for r in /mnt/g/diann-clean/raw/*.wiff; do FS="$FS --f G:\\diann-clean\\raw\\$(basename "$r")"; done
FO=""; for r in /mnt/g/entrapment-hye/orbi_aif/mzml/LFQ_Orbitrap_AIF_Condition_*_01.mzML; do FO="$FO --f G:\\entrapment-hye\\orbi_aif\\mzml\\$(basename "$r")"; done
dcheck() {
  if [ "$2" != 0 ] || ! grep -q "^6 files will be processed" "$1" || grep -q "^ERROR\|raw file corruption" "$1" \
     || [ ! -s "$(dirname "$1")/report.parquet" ]; then
    log "FAILED: $1 (exit $2)"; grep "^ERROR\|WARNING: possible\|files will be processed" "$1"; return 1
  fi
}
n=target
mkdir -p "$G/lib/$n"
log "DIA-NN library $n"
(cd "$G" && /usr/bin/time -v $D --fasta "$GW\\db\\$n\\target_plus_entrapment.fasta" --fasta-search --predictor --gen-spec-lib \
  --out-lib "$GW\\lib\\$n\\predicted" $E > "$G/lib/$n/libgen.log" 2>&1)
log "DIA-NN library $n exit $?"
[ -s "$G/lib/$n/predicted.predicted.speclib" ] || { log "library FAILED"; exit 1; }
for inst in orbi swath; do
  out="$inst/${n}_mbr_on"; files=$FS; [ "$inst" = orbi ] && files=$FO
  mkdir -p "$G/$out" "$G/quant/${inst}_${n}_mbr_on"
  log "DIA-NN $out"
  (cd "$G" && /usr/bin/time -v $D $files --lib "$GW\\lib\\$n\\predicted.predicted.speclib" --fasta "$GW\\db\\$n\\target_plus_entrapment.fasta" \
    --temp "$GW\\quant\\${inst}_${n}_mbr_on" --out "$GW\\${out//\//\\}\\report.parquet" $E --reanalyse > "$G/$out/diann.log" 2>&1)
  rc=$?; log "DIA-NN $out exit $rc"
  dcheck "$G/$out/diann.log" $rc
done
log "TARGET BASELINES DONE"
