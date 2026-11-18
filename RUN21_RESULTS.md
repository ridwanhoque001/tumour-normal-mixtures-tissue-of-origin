# Run 21 results: Part C, label-free conformal sets (5 seeds; plan RUN21_PLAN.md)

Composition estimator (no labels, no biopsy site): tissue of the simulated background correct in 96.8% of simulated mixtures;
correlation of estimated with true normal fraction 0.73; real liver-cohort metastases estimated as liver background in 88%.

Proposed model, coverage of 90% sets (mean set size; confident errors):
| Variant | Liver cohorts (356) | MET500 liver | MET500 other sites | TCGA primaries |
|---|---|---|---|---|
| C0 standard LAC | 0.41 (0.41; 0.1%) | 0.35 (0.37; 2.1%) | 0.55 (0.57; 2.0%) | 0.89 (0.90; 0.7%) |
| C1 never empty | 0.94 (1.00; 6.0%) | 0.60 (1.00; 40.3%) | 0.81 (1.00; 19.0%) | 0.97 (1.00; 2.8%) |
| C2 simulated, marginal | 0.70 (0.70; 0.2%) | 0.45 (0.50; 4.9%) | 0.64 (0.67; 3.0%) | 0.93 (0.94; 1.1%) |
| C3 simulated, composition-matched | 0.51 (0.52; 1.2%) | 0.43 (0.48; 5.2%) | 0.56 (0.58; 2.4%) | 0.89 (0.90; 0.7%) |
Site-mixing centroid, C3: 0.94 / 0.54 / 0.70 / 0.88 (confident errors 1.3% / 24.9% / 16.6% / 8.8%). Hybrid C3: 0.91 / 0.50 / 0.65 / 0.88.

## Reading against the pre-stated rule
- Part C pass rule (proposed, C3, coverage >= 0.85 on all three metastatic sets, size <= 6.9): NOT MET. Reported as a negative result.
- Composition-matched calibration did not beat marginal simulated calibration (C2), and neither restores coverage on MET500.
- Interpretation: the estimator finds the background tissue well, but matching on it does not recover coverage. For the proposed model,
  simulated tumour-normal mixtures are in-distribution (it was trained on such mixtures), so its scores on them stay high, while real
  metastases remain under-confident. The residual coverage gap is therefore NOT explained by normal-tissue admixture; it is more
  consistent with tumour-intrinsic change between primary and metastasis.
- What survives: the proposed model fails SAFELY. When it is unsure it returns an empty set (abstains) instead of a confident wrong
  answer; forcing an answer (C1) multiplies confident errors (MET500 liver 2.1% to 40.3%). The paper should present empty sets as an
  explicit "refer for further work-up" signal and report coverage honestly as not guaranteed under biopsy-site shift.
