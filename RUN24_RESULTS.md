# Run 24 results (5 seeds; plan RUN24_PLAN.md)
## A. Selective prediction, 2% confident-error target (proposed)
| Pool | Liver cohorts CE (answered) | MET500 liver | MET500 other | TCGA |
|---|---|---|---|---|
| A0 TCGA | 0.8 (86.6) | 8.5 (59.3) | 5.5 (75.1) | 1.5 (96.7) |
| A1 TCGA + simulated | 1.2 (90.2) | 10.1 (62.9) | 6.9 (77.9) | 1.8 (97.6) |
| A2 composition bins | 0.4 (57.8) | 5.4 (42.3) | 4.4 (63.8) | 1.5 (94.9) |
Rule (A1: CE at most 2% on all three metastatic sets): NOT MET. Oracle answer rate at 2% CE (descriptive, uses labels):
proposed 93.0 / 37.7 / 59.4; plain 2.0 / ~0 / 45.5; site-mixing centroid 97.6 / 30.4 / 44.2.
## B. Composition-gated hybrid
Gated: liver-cohort false LIHC 0.28%, acc 97.0; TCGA 97.0; MET500 74.4; MET500 other-site CE 2.99%, liver CE 4.07%; 19.6% of liver-cohort biopsies gated.
Proposed (same replicate): 3.71%, 94.0; 97.2; 75.0; 1.97%, 2.11%.
Rule: NOT MET, by 0.02 points on MET500 other-site CE (allowed 2.97%). Reported as promising secondary.
## C. Patient-bootstrap intervals: review_analysis.json (from run 20).
