# Run 20 plan: site-agnostic contamination baseline, confident errors for every model, and a hybrid (written 2026-11-14, before any run20 output)

Why: in run 19 the liver contamination-aware nearest centroid (ncc_contam, after Vincent 2014) made almost no false LIHC calls
(0.0% pooled against 2.5% for the proposed model), so the run 19 rule "competitive within 2 points" was NOT met.
That baseline only scans liver as the contaminating tissue, and run 19 did not measure confident errors for the centroid models.

Cohorts: GSE50760, GSE18549, GSE159216 (colorectal liver metastases) and GSE126078 (prostate liver metastases), plus MET500 and TCGA test.
GSE131418 is left out because every model calls every sample LGG on that array (runs 14 and 19); this is decided before running.
Seeds 0 to 4, same splits and training as run 19.

Models
 - ens_mlp (plain ensemble), proposed (site admixture + mixup ensemble): as run 19.
 - ncc, ncc_contam (liver only): as run 19.
 - ncc_site (new, no site knowledge): centroids rank((1 - a) x tumour centroid + a x normal centroid) for a in 0 to 0.8 and
   each of the 8 site tissues of the proposed pool; score = max over a and tissue.
 - hybrid (new): mean of proposed probabilities and ncc_site probabilities.
 Centroid scores become probabilities with a softmax whose temperature is fitted on the TCGA calibration set.

Metrics: accuracy, false LIHC, LAC 90% sets calibrated on TCGA calibration patients, confident error (set size 1 and wrong),
mean set size; for the pooled liver cohorts, MET500 by biopsy site, and TCGA test.

Pre-stated readings
 1. Fair comparison: the proposed model is compared with ncc_site (neither uses the biopsy site). Reported as is, with seed SD.
 2. Hybrid is recommended as the final model only if ALL hold (seed means): pooled false LIHC no more than 1 point above the best
    centroid model; TCGA accuracy no more than 1 point below proposed; MET500 overall accuracy no more than 1 point below proposed.
    Otherwise it is reported as a secondary analysis.
 3. The paper's main claim about confident errors stands only if the proposed model's pooled confident-error rate on the liver
    cohorts is no higher than that of ncc_site. Otherwise the claim is narrowed to "among neural classifiers".

## Amendment 1 (2026-11-14, after the first run 20 pass; reasons are technical, not model contrasts)
1. Bug: the temperature fit for centroid scores (LBFGS) returned NaN or a near-zero value in some replicates (ncc_contam seed 4 gave 0.8% TCGA accuracy).
   Fix: temperature chosen by grid search (log-spaced 0.001 to 1) on calibration negative log-likelihood.
2. Definition: the colorectal label is "COAD or READ" (one clinical answer), but the first pass built LAC sets over 33 separate classes,
   so a correct colorectal call split between COAD and READ often gave an EMPTY set (coverage 14% for the proposed model on the liver cohorts).
   Fix: sets are built after merging COAD and READ probabilities into one class (32 classes), for calibration and for every test set, for all models.
   Confident error, coverage and set size are reported on this merged scale. The first-pass numbers are kept in run20_pass1/ and mentioned in the paper.
3. Per-sample probabilities are saved (npz) so that later analyses need no retraining. Rules 1 to 3 above are unchanged.
