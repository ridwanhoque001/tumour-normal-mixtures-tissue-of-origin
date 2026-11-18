#!/bin/bash
cd /home/claude/liverlock
INFO="/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv"
while [ ! -f run18/DONE ]; do sleep 30; done
mkdir -p run19
for s in 0 1 2 3 4; do for c in crc50760 crc18549 crc159216 crc131418 prad126078; do
  [ -f run19/${c}_seed$s.json ] || COHORT=$c python3 run19_seed.py data "$INFO" $s run19/${c}_seed$s.json > run19/${c}_seed$s.log 2>&1
done; done
echo done > run19/DONE
