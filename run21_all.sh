#!/bin/bash
cd /home/claude/liverlock
INFO="/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv"
mkdir -p run21
for s in 0 1 2 3 4; do for c in crc50760 crc18549 crc159216 prad126078; do
  [ -f run21/${c}_seed$s.json ] || COHORT=$c python3 run21_seed.py data "$INFO" $s run21/${c}_seed$s.json > run21/${c}_seed$s.log 2>&1
done; done
echo done > run21/DONE
