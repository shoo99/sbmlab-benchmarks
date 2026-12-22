#!/bin/bash
# SCIEX TripleTOF 6600 SWATH .wiff (verified clean copies, G:\diann-clean\raw, md5 in G:\diann-clean\md5_raw.txt) -> centroided mzML for FragDIA.
# Vendor peak picking on MS1 and MS2 (FragPipe's guidance for SCIEX), 64-bit, zlib. Two files at a time.
M="/mnt/c/Program Files/ProteoWizard/ProteoWizard 3.0.25062.b2c4523/msconvert.exe"
cd /mnt/g/fp25-hye
one() { b=$1; echo "start $b $(date +%T)"; /usr/bin/time -f "$b %e s maxrss %M KB" "$M" "G:\\diann-clean\\raw\\$b.wiff" --mzML --64 --zlib \
  --filter "peakPicking vendor msLevel=1-" -o "G:\\fp25-hye\\mzml" > "mzml/$b.convert.log" 2>&1; echo "end $b $(date +%T) exit $?"; }
export -f one; export M
ls /mnt/g/diann-clean/raw/*.wiff | xargs -n1 basename | sed 's/\.wiff$//' | xargs -P 2 -I{} bash -c 'one {}'
echo ALL DONE $(date +%T)
