#!/bin/bash
cd /home/claude/liverlock
INFO="/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv"
for s in $@; do
  [ -f run15/seed$s.json ] && continue
  COHORT=crc50760 python3 run15_seed.py data "$INFO" $s run15/seed$s.json > run15/seed$s.log 2>&1
done
echo done > run15/DONE_$1
