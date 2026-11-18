# Run 24 plan: controlling confident errors, and a composition-gated hybrid (written 2026-11-16, before any run24 output)

Motivation (internal review of manuscript v1): coverage of 90% sets fails on metastases (Part C), so "fails safely" rests on
abstention; and the prediction-time centroid beats the proposed model on liver biopsies. Run 24 retrains exactly as run 21
(same seeds, cohorts GSE50760, GSE18549, GSE159216, GSE126078; MET500; TCGA) and saves every probability, including the simulated
calibration mixtures, plus the label-free composition estimate for every sample. All analyses below are then computed offline.

## A. Selective prediction with a controlled confident-error rate (label-free)
A model answers with its top label only if the top probability is at least t; otherwise it refers the case.
Confident error = answered and wrong, as a share of ALL cases. t is the smallest threshold whose 95% upper confidence bound
(Clopper-Pearson) of the confident-error rate on the calibration pool is at most 2%.
 - A0: pool = TCGA calibration patients only.
 - A1: pool = TCGA calibration patients plus simulated tumour-normal mixtures (label-free with respect to metastases).
 - A2: as A1, but t computed within the estimated-composition bins of run 21 (fallback as in run 21).
Reported for plain ensemble, proposed and site-mixing centroid: confident-error rate, answer rate, accuracy among answered, on the
four liver cohorts pooled, MET500 liver, MET500 other sites, TCGA test. Risk-coverage curves for all models (descriptive).
Pre-stated pass rule (proposed, A1, seed means): confident-error rate at most 2% on all three metastatic sets AND answer rate on the
liver cohorts at least the single-label rate of standard 90% sets (run 21 C0).

## B. Composition-gated hybrid (label-free)
If the estimated background of a sample is liver with an estimated normal fraction of at least 0.2, the sample is scored by the
liver-mixing centroid; otherwise by the proposed model. (Thresholds fixed here; no tuning.)
Pre-stated rule for recommending the gated hybrid: false LIHC on the liver cohorts at most 1.0%; TCGA accuracy no more than 1 point
below proposed; MET500 all-site accuracy no more than 1 point below proposed; confident errors (90% sets, COAD+READ merged) on
MET500 other sites no more than 1 point above proposed. Otherwise reported as secondary.

## C. Patient-level uncertainty (no new run)
Headline differences between proposed and plain (and proposed and site-mixing centroid) on the liver cohorts and MET500 get
patient-cluster bootstrap 95% intervals (10,000 resamples, seed 0 to 4 averaged per sample first).
