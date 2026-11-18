#!/bin/bash
cd /home/claude/liverlock
INFO="/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv"
mkdir -p run22
for s in 0 1 2 3 4; do for c in aurora crc162960; do
  [ -f run22/${c}_seed$s.json ] || COHORT=$c python3 run22_seed.py data "$INFO" $s run22/${c}_seed$s.json > run22/${c}_seed$s.log 2>&1
done; done
echo done > run22/DONE
