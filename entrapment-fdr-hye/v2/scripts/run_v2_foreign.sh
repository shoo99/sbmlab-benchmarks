#!/bin/bash
# Entrapment v2, Arabidopsis re-search (2026-11-30, user decision «다시 돌려라»): MaxQuant 2.8.1 and FragPipe 24.0 against
# the prefixed foreign database (ENTRAP_ accession, entry name and gene; sequences unchanged), same settings and verified
# raw files as the FDRBench v2 searches. Replaces the v1 unprefixed foreign searches used in manuscript v2c.
# FragPipe on then off (WSL, 16 threads), then MaxQuant MBR on and off in two lanes (16 threads each).
set -u
W=/home/sysoft/entrapment-hye/v2
G=/mnt/g/entrapment-hye/v2
GW='G:\entrapment-hye\v2'
DB=/home/sysoft/entrapment-hye/fdrbench
mkdir -p "$W" "$G"
log() { echo "== $(date '+%F %T') $*"; }
# ---- 2. FragPipe 24.0 (WSL disk) ----
FP=/home/sysoft/fp-hye
PH=$FP/fragpipe-24.0/tools/Philosopher/philosopher-v5.1.3-RC9
fpdb() {   # fpdb <db>: philosopher decoys + contaminants, as v1
  local d="$W/fpdb/$1"
  mkdir -p "$d"
  if ! ls "$d"/*decoys-contam-target_plus_entrapment.fasta.fas >/dev/null 2>&1; then
    (cd "$d" && cp "$G/db/$1/target_plus_entrapment.fasta" . && "$PH" workspace --init >/dev/null 2>&1 \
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
db=$(fpdb foreign)
fprun fp_foreign_mbr_on  "$db" 1
fprun fp_foreign_mbr_off "$db" 0
log "FragPipe foreign done"
# ---- 3. MaxQuant 2.8.1, two lanes (raw: verified copies, hard links) ----
MQ=/home/sysoft/mq-hye
mqrun() {   # mqrun <name> <db> <mbr True|False>
  local d="$G/mq/$1" p rc
  rm -rf "$d"; mkdir -p "$d/raw"
  for r in /mnt/g/dda-clean/raw/*.raw; do ln -f "$r" "$d/raw/"; done
  p="$d/mqpar.xml"
  python3 - "$MQ/mqpar.xml" "$p" "$d/raw" "$G/db/$2/entrapment.fasta" "$3" <<'PY'
import sys, re
src, dst, rawdir, efasta, mbr = sys.argv[1:]
s = open(src).read()
s = s.replace('/home/sysoft/mq-hye/raw/', rawdir.rstrip('/') + '/')
s = re.sub(r'<matchBetweenRuns>(True|False)</matchBetweenRuns>', f'<matchBetweenRuns>{mbr}</matchBetweenRuns>', s, count=1)
blocks = re.findall(r'      <FastaFileInfo>.*?</FastaFileInfo>\n', s, re.S)
human = [b for b in blocks if 'human_9606' in b][0]
s = s.replace(human, human + human.replace(re.search(r'<fastaFilePath>(.*?)</fastaFilePath>', human).group(1), efasta), 1)
open(dst, 'w').write(s)
print(dst, 'fasta entries:', s.count('<FastaFileInfo>'), 'mbr:', mbr)
PY
  log "MaxQuant $1"
  (cd "$MQ" && /usr/bin/time -v /home/sysoft/.dotnet/dotnet MaxQuant_v2.8.1.0/bin/MaxQuantCmd.dll "$p" > "$d/maxquant.log" 2>&1)
  rc=$?; log "MaxQuant $1 exit $rc"
  find "$d/raw" -mindepth 1 -maxdepth 1 -type d ! -name combined -exec rm -rf {} +
  rm -f "$d"/raw/*.raw "$d"/raw/*.index
  rm -rf "$d/raw/combined/search" "$d/raw/combined/proc" "$d/raw/combined/andromedaIndex" 2>/dev/null
  [ $rc = 0 ] && [ -s "$d/raw/combined/txt/proteinGroups.txt" ] || { log "MaxQuant $1 FAILED"; return 1; }
}
( mqrun mq_foreign_mbr_on  foreign True  > "$W/lane_foreign_on.log"  2>&1; echo "lane exit $?" >> "$W/lane_foreign_on.log" ) &
( mqrun mq_foreign_mbr_off foreign False > "$W/lane_foreign_off.log" 2>&1; echo "lane exit $?" >> "$W/lane_foreign_off.log" ) &
wait
cat "$W/lane_foreign_on.log" "$W/lane_foreign_off.log"
log "ALL DONE"
