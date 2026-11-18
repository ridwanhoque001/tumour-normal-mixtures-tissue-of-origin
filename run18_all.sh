#!/bin/bash
cd /home/claude/liverlock
INFO="/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv"
for s in 0 1 2 3 4; do
  [ -f run18/seed$s.json ] || python3 run18_seed.py data "$INFO" $s run18/seed$s.json > run18/seed$s.log 2>&1
done
echo done > run18/DONE
