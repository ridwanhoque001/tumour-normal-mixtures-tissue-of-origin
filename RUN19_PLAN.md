# Run 19 plan: comparison with existing ways of handling normal-tissue contamination (written 2026-11-14, before output)

Reviewers will ask how the proposed training compares with existing remedies (Vincent 2014; Perell 2014; TransCUPtomics, which trains with normal tissues as classes).
Same seeds (0 to 4), splits, gene selection and native-format liver cohorts as run 14 (one process per cohort, COHORT env).

Baselines added:
 B1 normcls: same MLP trained with GTEx normal tissues (training donors, mapped to EB++ units) as extra classes; prediction = softmax renormalised over the 33 tumour classes; ensemble of 5.
 B2 ncc: nearest centroid on within-sample ranks (Spearman), class centroids from training tumours.
 B3 ncc_contam: contamination-aware nearest centroid in the spirit of Vincent 2014: for a biopsy of known site (liver), each class centroid is replaced by
    rank((1 - a) x tumour centroid + a x liver centroid) for a in {0, 0.1, ..., 0.8}; score = max over a of the Spearman correlation. Uses the known biopsy site.
Compared with: plain ensemble, generic admixture, proposed (as in run 14).
Endpoints (as run 14): false-LIHC and accuracy in liver metastases per cohort, patient-level, pooled over the four colorectal studies; plus MET500 liver biopsies.
No rule decides the paper's claim; all results are reported. Pre-stated reading: the proposed model is "competitive" if its pooled false-LIHC is no worse than the best baseline by more than 2 points.
