#!/bin/bash
# FragPipe 25.0 on the PXD028735 HYE benchmark. 1) SWATH 6 runs, DIA-PredLib (FragDIA, default recommended DIA workflow), same targets as the DIA-NN runs.
# 2) Orbitrap DDA 6 runs, LFQ-MBR defaults, same FASTA and manifest as the FragPipe 24 clean run (~/dda-clean/fp/fp_target_only_mbr_on).
cd /home/sysoft/fp25-hye
export JAVA_HOME=/home/sysoft/.jdk/jdk-21.0.12.1+1-jre PATH=/home/sysoft/.jdk/jdk-21.0.12.1+1-jre/bin:$PATH
run() { echo "== $1 start $(date '+%F %T')"; /usr/bin/time -v fragpipe-25.0/bin/fragpipe --headless --workflow $2 --manifest $3 --workdir $4 --ram 50 --threads 24 > $1.log 2>&1; echo "== $1 end $(date '+%F %T') exit $?"; }
run swath_predlib swath_predlib.workflow swath.fp-manifest /mnt/g/fp25-hye/swath_predlib
run dda_lfqmbr dda_lfqmbr.workflow dda.fp-manifest /home/sysoft/fp25-hye/dda_lfqmbr
echo ALL DONE $(date '+%F %T')
