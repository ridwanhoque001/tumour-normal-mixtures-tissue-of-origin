# Run 22 plan: Part D, multi-site metastasis test (written 2026-11-14, before any run22 output)

Cohorts (native submitter values, processed as LIVER_LOCKED_PLAN.md: gene sums, within-sample ranks, no cross-sample normalisation):
 - AURORA US (GSE209998, breast cancer, RNA-seq counts): all 79 metastases across 19 biopsy sites (liver 18, lymph node 11, brain 9,
   lung 8, chest wall 7, others). DISCLOSURE: AURORA was the locked external test of run 9 for overall accuracy; its per-site
   uncertainty results were never computed. It is therefore a re-use, not a blind test, for top-1 accuracy.
 - GSE162960 (rectal cancer, RSEM counts, Ensembl IDs mapped with HGNC): 6 liver metastasis samples from 2 patients (descriptive only),
   45 pretreatment rectal biopsies (primaries, reported as a check of primary accuracy). New to this project.
Training, models and set variants C0 to C3 exactly as run 21; seeds 0 to 4.

Endpoints (proposed model; all reported for plain ensemble, site-mixing centroid and hybrid too):
 1. AURORA metastases by site group (liver; lymph node; brain; lung and pleura; other): accuracy, false LIHC, confident errors, and C3 coverage/size.
 2. Pre-stated reading: Part C counts as replicated in AURORA if C3 coverage of the proposed model is at least 0.85 on all AURORA metastases
    with mean set size not above 6.9. Site groups with fewer than 10 patients are descriptive.
 3. The composition estimator's tissue call by biopsy site (does it find liver background in liver biopsies, lung in lung, and so on).
