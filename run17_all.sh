#!/bin/bash
cd /home/claude/liverlock
INFO="/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv"
for s in 0 1 2 3 4; do
  [ -f run17/seed$s.json ] || python3 run17_seed.py data "$INFO" $s run17/seed$s.json > run17/seed$s.log 2>&1
done
for s in 0 1 2 3 4; do
  [ -f run17/abl_seed$s.json ] || ABLATE=1 python3 run17_seed.py data "$INFO" $s run17/abl_seed$s.json > run17/abl_seed$s.log 2>&1
done
echo done > run17/DONE
