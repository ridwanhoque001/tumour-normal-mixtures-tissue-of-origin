#!/bin/bash
cd /home/claude/liverlock
INFO="/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv"
for c in crc50760 crc18549 crc131418 crc159216 prad126078; do
  for s in 0 1 2 3 4; do
    [ -f run14/${c}_seed$s.json ] && continue
    COHORT=$c python3 run14_seed.py data "$INFO" $s run14/${c}_seed$s.json > run14/${c}_seed$s.log 2>&1
  done
done
echo ALLDONE > run14/DONE
