#!/bin/bash
cd /home/claude/rerun/work
INFO="/mnt/user-data/uploads/Cancer Dataset/sample_info_with_cancer_type.csv"
for s in 0 1 2 3 4; do for c in crc159216 crc18549 prad126078 crc50760; do
  [ -f run25/${c}_seed$s.json ] && continue
  while pgrep -f "run24_seed.py" >/dev/null; do sleep 10; done
  M=""; [ $c = crc159216 ] && M=1
  env MECH=$M COHORT=$c python3 run25_seed.py data "$INFO" $s run25/${c}_seed$s.json > run25/${c}_seed$s.log 2>&1
done; done
echo done > run25/DONE
