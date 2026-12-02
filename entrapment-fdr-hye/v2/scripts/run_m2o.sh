#!/bin/bash
# Many-to-one shuffled entrapment, follow-up (2026-12-01, user choice (가)): FragPipe 24.0, MBR off only (FragPipe
# protein-group counts are identical with MBR on and off), against make_entrapment.py shuffle 1 --prefix-names with
# seeds 5 (same sequences as the original many-to-one database, names and genes now prefixed), 6 and 7.
# Same workflow, manifest (verified mzML), threads and RAM as the v2 searches (run_v2_foreign.sh). Sequential, because
# FragPipe writes calibration files next to the mzML files.
set -u
W=/home/sysoft/entrapment-hye/m2o
FP=/home/sysoft/fp-hye
PH=$FP/fragpipe-24.0/tools/Philosopher/philosopher-v5.1.3-RC9
log() { echo "== $(date '+%F %T') $*"; }
fpdb() {   # fpdb <p5|p6|p7>: philosopher decoys + contaminants, as v1/v2
  local d="$W/fpdb/$1"
  mkdir -p "$d"
  if ! ls "$d"/*decoys-contam-target_plus_entrapment.fasta.fas >/dev/null 2>&1; then
    (cd "$d" && cp "$W/$1/target_plus_entrapment.fasta" . && "$PH" workspace --init >/dev/null 2>&1 \
      && "$PH" database --custom target_plus_entrapment.fasta --contam > philosopher.log 2>&1; "$PH" workspace --clean >/dev/null 2>&1)
  fi
  ls "$d"/*decoys-contam-target_plus_entrapment.fasta.fas | head -1
}
fprun() {   # fprun <name> <db file> <mbr 0|1>
  local wf="$W/fp/$1.workflow" d="$W/fp/$1" try rc
  mkdir -p "$W/fp"
  if [ -s "$d/combined_protein.tsv" ] && grep -q "Exit status: 0" "$d.log" 2>/dev/null; then log "FragPipe $1 already done"; return 0; fi
  for try in 1 2; do
    sed -e "s#^database.db-path=.*#database.db-path=$2#" -e "s#^ionquant.mbr=.*#ionquant.mbr=$3#" "$FP/hye_lfq_mbr.workflow" > "$wf"
    rm -rf "$d"; mkdir -p "$d"
    log "FragPipe $1"
    (cd "$FP" && JAVA_HOME=/home/sysoft/.jdk/jdk-21.0.12.1+1-jre PATH=/home/sysoft/.jdk/jdk-21.0.12.1+1-jre/bin:$PATH \
      /usr/bin/time -v fragpipe-24.0/bin/fragpipe --headless --workflow "$wf" --manifest /home/sysoft/dda-clean/hye.fp-manifest --workdir "$d" \
      --config-tools-folder "$FP/fptools" --config-diann "$FP/fragpipe-24.0/tools/diann/1.8.2_beta_8/linux/diann-1.8.1.8" \
      --config-python /usr/bin/python3 --threads 16 --ram 24 > "$d.log" 2>&1)
    rc=$?; log "FragPipe $1 exit $rc (try $try)"
    [ $rc = 0 ] && [ -s "$d/combined_protein.tsv" ] && return 0
    sleep 60
  done
  log "FragPipe $1 FAILED"; return 1
}
for s in p5 p6 p7; do
  db=$(fpdb $s); log "db $s: $db"
  fprun fp_m2o_${s}_mbr_off "$db" 0
done
log "ALL DONE"
