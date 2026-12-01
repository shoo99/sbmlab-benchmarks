#!/bin/bash
# Entrapment v2 (2026-11-23), after the referee-style review (REVIEW_referee.md M1, M2, M3, M4, M6):
#   shuffled entrapment rebuilt with FDRBench 1.1.1 (one twin per target peptide, r = 1), three seeds s1 s2 s3;
#   all entrapment headers renamed (ENTRAP_ accession, entry name and gene), so DIA-NN cannot group an entrapment
#   protein with a target by gene name; the foreign (Arabidopsis) sequences are unchanged, only their headers.
# Searches (settings unchanged from v1; raw files: the verified copies):
#   DIA-NN 2.3.2 (Windows, 24 threads): new predicted library per database; Orbitrap DIA and TripleTOF SWATH, MBR on
#     (--reanalyse). MBR off = the first-pass report of the same run (report-first-pass.parquet), not --use-quant.
#     Databases s1, foreign, s2, s3. Repeats for engine determinism: Orbitrap s1 MBR on again; Orbitrap s1 as a fresh
#     search without --reanalyse (checks that the first-pass report equals an MBR-off search).
#   FragPipe 24.0 (WSL): s1 s2 s3, MBR on/off; s1 on/off again (repeat).  Foreign: MBR-relevant headers not used
#     by FragPipe/MaxQuant grouping, so the v1 foreign searches stand.
#   MaxQuant 2.8.1 (WSL, two lanes of 16 threads): s1 s2 s3, MBR on (lane 1) and off (lane 2); then s1 MBR off again.
set -u
W=/home/sysoft/entrapment-hye/v2
G=/mnt/g/entrapment-hye/v2
GW='G:\entrapment-hye\v2'
DB=/home/sysoft/entrapment-hye/fdrbench
mkdir -p "$W" "$G"
log() { echo "== $(date '+%F %T') $*"; }

# ---- 0. databases on G: for DIA-NN ----
for n in s1 s2 s3 foreign; do
  src=$DB/${n/s/seed}; [ "$n" = foreign ] && src=$DB/foreign
  mkdir -p "$G/db/$n"
  cp "$src/target_plus_entrapment.fasta" "$src/entrapment.fasta" "$src/entrapment_info.json" "$G/db/$n/"
done
log "databases copied"

# ---- 1. DIA-NN chain (Windows exe, background) ----
D=/mnt/c/DIA-NN/2.3.2/diann.exe
E="--threads 24 --verbose 1 --qvalue 0.01 --matrices --cut K*,R* --missed-cleavages 1 --min-pep-len 7 --max-pep-len 30 --min-pr-charge 2 --max-pr-charge 4 --min-pr-mz 300 --max-pr-mz 1800 --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M --rt-profiling"
FS=""; for r in /mnt/g/diann-clean/raw/*.wiff; do FS="$FS --f G:\\diann-clean\\raw\\$(basename "$r")"; done
FO=""; for r in /mnt/g/entrapment-hye/orbi_aif/mzml/LFQ_Orbitrap_AIF_Condition_*_01.mzML; do FO="$FO --f G:\\entrapment-hye\\orbi_aif\\mzml\\$(basename "$r")"; done
dcheck() {   # DIA-NN exits 0 even when it reads nothing
  if [ "$2" != 0 ] || ! grep -q "^6 files will be processed" "$1" || grep -q "^ERROR\|raw file corruption" "$1" \
     || [ ! -s "$(dirname "$1")/report.parquet" ]; then
    log "FAILED: $1 (exit $2)"; grep "^ERROR\|WARNING: possible\|files will be processed" "$1"; return 1
  fi
}
dlib() {   # dlib <db>
  local n=$1
  mkdir -p "$G/lib/$n"
  log "DIA-NN library $n"
  (cd "$G" && /usr/bin/time -v $D --fasta "$GW\\db\\$n\\target_plus_entrapment.fasta" --fasta-search --predictor --gen-spec-lib \
    --out-lib "$GW\\lib\\$n\\predicted" $E > "$G/lib/$n/libgen.log" 2>&1)
  local rc=$?; log "DIA-NN library $n exit $rc"
  [ $rc = 0 ] && [ -s "$G/lib/$n/predicted.predicted.speclib" ]
}
dsearch() {   # dsearch <orbi|swath> <db> <tag> <extra args...>
  local inst=$1 n=$2 tag=$3; shift 3
  local out="$inst/${n}_$tag" files=$FS; [ "$inst" = orbi ] && files=$FO
  mkdir -p "$G/$out" "$G/quant/${inst}_${n}_$tag"
  log "DIA-NN $out"
  (cd "$G" && /usr/bin/time -v $D $files --lib "$GW\\lib\\$n\\predicted.predicted.speclib" --fasta "$GW\\db\\$n\\target_plus_entrapment.fasta" \
    --temp "$GW\\quant\\${inst}_${n}_$tag" --out "$GW\\${out//\//\\}\\report.parquet" $E "$@" > "$G/$out/diann.log" 2>&1)
  local rc=$?; log "DIA-NN $out exit $rc"
  dcheck "$G/$out/diann.log" $rc
}
diann_chain() {
  dlib s1 && dlib foreign && dlib s2 && dlib s3 || { log "library FAILED"; return 1; }
  dsearch orbi s1 mbr_on --reanalyse
  dsearch orbi foreign mbr_on --reanalyse
  dsearch swath s1 mbr_on --reanalyse
  dsearch swath foreign mbr_on --reanalyse
  dsearch orbi s2 mbr_on --reanalyse
  dsearch orbi s3 mbr_on --reanalyse
  dsearch swath s2 mbr_on --reanalyse
  dsearch swath s3 mbr_on --reanalyse
  dsearch orbi s1 mbr_on_repeat --reanalyse
  dsearch orbi s1 mbr_off_fresh
  log "DIA-NN chain done"
}
( diann_chain > "$W/diann.chain.log" 2>&1 ) &
DPID=$!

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
for n in s1 s2 s3; do
  db=$(fpdb $n)
  fprun fp_${n}_mbr_on  "$db" 1
  fprun fp_${n}_mbr_off "$db" 0
done
db=$(fpdb s1)
fprun fp_s1_mbr_on_repeat  "$db" 1
fprun fp_s1_mbr_off_repeat "$db" 0
log "FragPipe chain done"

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
lane_on()  { mqrun mq_s1_mbr_on s1 True;  mqrun mq_s2_mbr_on s2 True;  mqrun mq_s3_mbr_on s3 True; }
lane_off() { mqrun mq_s1_mbr_off s1 False; mqrun mq_s2_mbr_off s2 False; mqrun mq_s3_mbr_off s3 False; mqrun mq_s1_mbr_off_repeat s1 False; }
( lane_on  > "$W/lane_on.log"  2>&1; echo "lane_on exit $?"  >> "$W/lane_on.log" ) &
( lane_off > "$W/lane_off.log" 2>&1; echo "lane_off exit $?" >> "$W/lane_off.log" ) &
wait $(jobs -p | grep -v "^$DPID$")
cat "$W/lane_on.log" "$W/lane_off.log"
log "WSL chain done; waiting for DIA-NN"
wait $DPID
cat "$W/diann.chain.log"
log "ALL DONE"
