# Run 19 results: existing remedies as baselines (5 seeds; plan RUN19_PLAN.md)

Liver metastasis cohorts (patients): GSE50760 18, GSE18549 25, GSE159216 283, GSE131418 196, GSE126078 (prostate) 30.
GSE131418 is uninformative again (every model calls every sample LGG; centroid model calls LIHC), as in run 14.

| Model | TCGA acc | Pooled false LIHC (all 5) | Pooled acc (all 5) | Excl. GSE131418: false LIHC | acc | MET500 liver acc | MET500 liver false LIHC | MET500 all acc |
|---|---|---|---|---|---|---|---|---|
| Plain ensemble | 0.949 | 20.3% | 41.3% | 31.4% | 64.0% | 39.2% | 45.9% | 65.9% |
| Normal tissues as classes (TransCUPtomics-like) | 0.952 | 22.3% | 40.7% | 34.6% | 63.1% | 38.9% | 45.5% | 65.7% |
| Nearest centroid | 0.863 | 24.7% | 48.3% | 7.1% | 74.9% | 38.7% | 22.9% | 62.3% |
| Liver-contamination centroid (Vincent-like) | 0.862 | 0.0% | 61.1% | 0.1% | 94.7% | 59.2% | 3.1% | 68.3% |
| Generic admixture | 0.943 | 3.6% | 57.5% | 5.6% | 89.1% | 56.7% | 18.0% | 71.2% |
| Proposed | 0.958 | 2.5% | 60.3% | 3.8% | 93.5% | 60.0% | 13.5% | 75.1% |

## Reading
- Pre-stated rule (proposed within 2 points of the best baseline on pooled false LIHC): NOT MET. Proposed 2.5% against 0.0% for the
  liver-contamination centroid (3.8% against 0.1% without GSE131418).
- Normal tissues as extra classes does not help (as bad as the plain model).
- The contamination centroid pays on primaries (TCGA 86% against 96%) and on MET500 overall (68% against 75%); liver-biopsy accuracy is similar.
- Consequence: the paper cannot claim the best false-LIHC rate. Run 20 (pre-specified) tests a site-agnostic version of the centroid
  baseline, confident errors for all models, and a hybrid.
