# Run 20 results (5 seeds, after Amendment 1; plan RUN20_PLAN.md)
COAD and READ merged for sets and accuracy (so TCGA accuracy is higher than in run 19). Liver cohorts: GSE50760, GSE18549, GSE159216, GSE126078 (356 patients).

| Model | TCGA acc | TCGA CE | Liver cohorts acc | false LIHC | CE | coverage | set size | MET500 liver acc | CE | MET500 other acc | CE | MET500 all acc |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Plain network | 96.5 | 0.8 | 68.3 | 28.3 | 6.7 | 14 | 0.21 | 40.3 | 20.3 | 76.5 | 3.5 | 66.3 |
| Centroid | 88.9 | 8.5 | 77.7 | 6.9 | 17.7 | 77 | 1.01 | 38.7 | 47.5 | 71.3 | 19.3 | 62.2 |
| Centroid + liver mixing (knows site) | 88.7 | 7.8 | 97.4 | 0.0 | 1.0 | 94 | 0.95 | 58.9 | 20.7 | 71.7 | 20.6 | 68.1 |
| Centroid + site mixing (no site input) | 88.4 | 8.3 | 97.4 | 0.0 | 1.0 | 94 | 0.95 | 58.0 | 25.2 | 72.6 | 16.8 | 68.5 |
| Proposed | 97.2 | 0.7 | 94.0 | 3.5 | 0.1 | 42 | 0.42 | 59.7 | 2.1 | 81.0 | 2.0 | 75.0 |
| Hybrid | 95.6 | 1.9 | 95.2 | 2.6 | 0.2 | 91 | 0.92 | 61.8 | 5.0 | 79.8 | 4.3 | 74.7 |
(all %, seed means; SDs in run20/aggregate.json; CE = confident error)

## Reading against the pre-stated rules
1. Fair comparison (no site input): the site-mixing centroid beats the proposed model on liver-cohort accuracy (97.4 vs 94.0) and false LIHC (0.0 vs 3.5);
   the proposed model beats it on primaries (97.2 vs 88.4), MET500 overall (75.0 vs 68.5) and confident errors in every setting
   (TCGA 0.7 vs 8.3; liver cohorts 0.1 vs 1.0; MET500 liver 2.1 vs 25.2; MET500 other 2.0 vs 16.8).
2. Hybrid as final model: NOT MET (false LIHC 2.6 vs 0.0, more than 1 point; TCGA accuracy 1.6 points below proposed). Reported as secondary.
3. Confident-error claim: MET (proposed 0.1% vs 1.0% for the site-mixing centroid). The claim stands against all baselines.

## New finding that needs reporting
- The neural models return EMPTY 90% sets for most liver-cohort biopsies (proposed: coverage 42%, mean size 0.42). They rarely give a wrong
  single answer, but the 90% guarantee fails under biopsy-site shift. The centroid models keep coverage near 90% because their
  temperature-scaled probabilities are flatter. This is the motivation for Part C (label-free recalibration for the biopsy site).
- Prediction-time mixing does not need the biopsy site: scanning all eight site tissues works as well as scanning liver only.
- First-pass numbers (bug and un-merged colorectal label) are kept in run20_pass1/; the conclusions did not change.
