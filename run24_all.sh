#!/bin/bash
cd /home/claude/liverlock
while read c s; do [ -f run24/${c}_seed$s.json ] && continue
  COHORT=$c python3 run24_seed.py data "/mnt/user-data/uploads/Cancer Dataset - 2/sample_info_with_cancer_type.csv" $s run24/${c}_seed$s.json > run24/${c}_seed$s.log 2>&1
done < run24/jobs.txt
echo done > run24/DONE
