# Run 23 results (AURORA, 5 seeds; plan RUN23_PLAN.md)

## A. Real lymph node tissue in the admixture pool
| Model | MET500 LN acc | LN coverage | LN conf. err | MET500 liver acc | MET500 all acc | TCGA acc | AURORA LN acc / coverage |
|---|---|---|---|---|---|---|---|
| Plain | 80.6 | 62.0 | 3.6 | 39.0 | 65.9 | 96.6 | 90.9 / 87.3 |
| Proposed | 84.6 | 65.3 | 1.4 | 59.2 | 74.9 | 97.1 | 90.9 / 87.3 |
| Proposed + lymph node | 84.0 | 63.8 | 1.2 | 60.0 | 75.1 | 97.1 | 90.9 / 90.9 |
Composition estimator with a lymph node option: 31% of MET500 lymph node biopsies estimated as lymph node background (none possible before).
Rule (coverage +5 points or confident errors halved, no loss elsewhere): NOT MET. Lymph node background is not a weakness of the
proposed model: its lymph node accuracy (85%) and confident errors (1.4%) were already good, so there was little to gain.

## B. Primary-plus-normal twins (29 patients, 41 metastases; patients as units)
| Model | P(true): primary | twin | metastasis | Coverage: primary | twin | metastasis |
|---|---|---|---|---|---|---|
| Plain | 0.930 | 0.759 | 0.691 | 0.845 | 0.645 | 0.530 |
| Proposed | 0.921 | 0.923 | 0.852 | 0.879 | 0.853 | 0.752 |
| Proposed + lymph node | 0.930 | 0.935 | 0.856 | 0.879 | 0.884 | 0.772 |
Proposed, twin minus metastasis: probability +0.071 (95% CI 0.015 to 0.133); coverage +0.101 (95% CI -0.045 to 0.246).
By site (probability, proposed): lung +0.27 (8 patients), liver +0.10 (12), brain +0.04 (9), lymph node +0.04 (9).

Pre-stated reading: MIXED (the probability difference is above zero but below the 0.10 threshold; the coverage difference is below 0.15 and its CI includes 0).

Descriptive decomposition (not pre-specified; reported as such): of the plain network's drop from primary to metastasis (0.24),
the tissue mix accounts for 0.17 (about 70%) and the rest (0.07) is not explained by the mix. For the proposed model the tissue mix
accounts for none of the drop (twin equals primary, 0.923 against 0.921); the remaining 0.07 is the same size as the plain model's
unexplained part. So: training on mixtures removes the composition part of the error, and what is left is a smaller change that the
mixture cannot reproduce, largest in lung metastases. This supports, but does not prove, tumour-intrinsic change as the cause of the
coverage gap left in Part C; with 29 patients the evidence is modest.
