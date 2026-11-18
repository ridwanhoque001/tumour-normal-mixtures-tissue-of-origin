# Run 16 plan: site-conditional calibration (B2), exploratory
Written 2026-11-12 before any B2 output. Only seed0 structure was inspected (keys, shapes), not results.

Data: MET500 development cohort, 437 samples, seeds 0-4 (seed-mean not used; analysed per seed then summarised).
Models: ens_mlp, admix_generic, proposed. Score: LAC, s = 1 - p(true class). alpha = 0.10.

Calibration schemes (all evaluated on held-out MET500 patients, 5-fold patient cross-fitting, fold assignment fixed by patient hash):
 M0 marginal: threshold from the original TCGA calibration set (cal_prob, cal_y). No MET500 data used.
 M1 pooled-MET500: threshold from MET500 patients in the other 4 folds (all sites pooled).
 M2 Mondrian-by-site: threshold from other-fold MET500 samples of the same biopsy site when n >= 20; otherwise fall back to M1.
Sites with fewer than 15 samples in total are grouped as "other".

Outcomes (per model, per scheme): held-out coverage overall; coverage by site; mean set size; confident-error rate (set size 1 and wrong); worst-site coverage among sites with n >= 15.
Uncertainty: patient bootstrap (2,000) for differences M2-M0 and M2-M1 in overall coverage, set size, confident errors.
Prespecified reading: M2 is useful only if worst-site coverage moves toward 0.90 without set size rising by more than 20% and confident errors not rising.
Caveat stated in advance: MET500 cross-fit calibration uses target-domain labels, so it is a deployment-calibration idea, not a label-free method; results are development-cohort and exploratory.
