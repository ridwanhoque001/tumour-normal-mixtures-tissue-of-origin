# Run 15 plan: purity dose-response and coverage by biopsy site (MET500)

Written 2026-11-12 (UTC) before any run 15 output exists. Models and training are unchanged from run 14
(logreg, mlp, ens_mlp, mixup, admix_generic, proposed; seeds 0 to 4; LAC conformal at 90%; GTEx normals).

STATUS OF THE DATA: MET500 served as development data for the method (the remedy was designed after MET500
exposed the failure). These analyses are therefore exploratory characterisations of the development cohort,
not confirmatory tests, and will be reported that way.

Unit: MET500 patient (one biopsy per patient, polyA first), outcomes averaged over seeds 0 to 4 per patient.
Intervals: patient bootstrap, 10,000 resamples, 95% percentile; smallest resolvable P 0.0001.

## Analysis A: dose-response with tumour content (tc)
A1. Confident-error rate and top-1 accuracy by tc bin (<0.4, 0.4 to 0.6, 0.6 to 0.8, >=0.8) for ens_mlp,
    admix_generic and proposed.
A2. Primary quantity: linear slope of confident-error indicator on tc (per +0.1 tc), per model, and the paired
    difference in slopes proposed minus ens_mlp. Hypothesis (direction fixed now): confident errors rise as tc
    falls for ens_mlp, and the slope is flatter for proposed. Patients with missing tc are excluded and counted.
## Analysis B: coverage by biopsy site
B1. Coverage (true label in set), mean set size and confident-error rate by biopsy_tissue for sites with
    n >= 15 patients; marginal target 0.90. Report every such site, including those at or above target.
B2. Only if B1 shows a site with coverage below 0.85 for ens_mlp or proposed: site-conditional (Mondrian)
    calibration on MET500 with 5-fold patient cross-fitting, compared on held-out folds.
## Not planned
No new model families in this run. Baselines (gradient boosting, rank-based) will be planned separately
before they are run. Negative or null results will be reported in full.
