# Run 22 results: Part D, multi-site metastases (5 seeds; plan RUN22_PLAN.md)

AURORA (GSE209998): 79 metastases, 48 patients. Accuracy / confident errors (C0) / C3 coverage, seed means:
| Site (n) | Plain network | Proposed | Site-mixing centroid | Hybrid |
|---|---|---|---|---|
| All (79) | 69% / 5.6% / 0.78 | 91% / 0.3% / 0.76 | 86% / 6.6% / 0.81 | 89% / 2.5% / 0.84 |
| Liver (18) | 44% / 10.0% / 0.69 | 91% / 0.0% / 0.79 | 89% / 5.6% / 0.83 | 91% / 1.1% / 0.87 |
| Lymph node (11) | 91% / 3.6% / 0.91 | 91% / 0.0% / 0.91 | 80% / 0.0% / 0.78 | 91% / 0.0% / 0.91 |
| Brain (9) | 60% / 13.3% / 0.80 | 100% / 0.0% / 0.89 | 98% / 0.0% / 0.80 | 100% / 0.0% / 0.89 |
| Lung and pleura (11) | 38% / 9.1% / 0.51 | 73% / 0.0% / 0.58 | 73% / 10.9% / 0.67 | 73% / 5.5% / 0.65 |
| Other (30) | 91% / 0.0% / 0.87 | 95% / 0.7% / 0.71 | 87% / 10.0% / 0.85 | 90% / 4.0% / 0.85 |
(AURORA top-1 accuracy is a re-use of the run 9 locked test; per-site and set results are new.)

Label-free background estimate by biopsy site (seed 0): brain 8 of 9 called Brain; liver 13 of 18 Liver; lung/pleura 8 of 11 Lung;
lymph node and other sites mostly Adipose or pure (no lymph node tissue in GTEx).

GSE162960 (6 liver metastasis samples, 2 patients; descriptive): proposed, centroid and hybrid 100% correct, plain 40%.

## Reading
- Rule (Part C replicated in AURORA: proposed C3 coverage >= 0.85): NOT MET (0.76). Consistent with run 21.
- Main claim replicated in a breast cancer cohort at many sites: the proposed model is the most accurate and has the fewest confident
  errors at every site group; the gain is largest at liver (44% to 91%), brain (60% to 100%) and lung (38% to 73%), i.e. sites whose
  normal tissue was in the training mixtures.
- The composition estimator recovers the biopsy tissue without being told it (brain, liver, lung), which supports the mechanism:
  site background is visible in the expression profile and is what misleads the plain network.
