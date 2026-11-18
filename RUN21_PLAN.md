# Run 21 plan: Part C, label-free conformal sets under biopsy-site shift (written 2026-11-14, before any run21 output)

Problem (run 20): with standard LAC sets calibrated on TCGA primaries, the proposed model returns EMPTY 90% sets for most liver biopsies
(coverage 42% on the liver cohorts). We need sets that keep about 90% coverage on metastatic biopsies WITHOUT any labelled metastases.

Idea (ONE_PAPER_BLUEPRINT.md, Part C): calibrate on simulated tumour-normal mixtures whose composition matches what we estimate for each test biopsy.
 - Simulated calibration set: each TCGA calibration tumour (labels known) mixed in linear space with a GTEx normal from donors NOT used for
   training augmentation (gtex_eval), 6 draws per tumour: tissue uniform over the 8 site tissues, tumour fraction U(0.3, 1); re-ranked.
 - Composition estimate (no labels, no biopsy site): the site-mixing centroid scan of run 20; the best-matching (tissue, normal fraction) pair.
   The same estimator is applied to simulated and real samples, so calibration conditions on ESTIMATED composition, never the true one.

Variants (all on the COAD+READ merged scale of run 20, alpha = 0.10, seeds 0 to 4, cohorts as run 20):
 - C0 standard LAC on TCGA calibration tumours (run 20 baseline).
 - C1 C0 plus the top label whenever the set is empty (never-empty sets).
 - C2 marginal simulated calibration: LAC threshold from TCGA calibration tumours plus all simulated mixtures.
 - C3 composition-conditional: threshold from calibration samples (real plus simulated) in the same estimated-composition bin
   (pure; or tissue x normal-fraction bin {0.1-0.2, 0.3-0.4, 0.5-0.8}); bins with fewer than 100 samples fall back to the tissue, then to C2.
Models: plain ensemble, proposed, site-mixing centroid, hybrid.

Pre-stated pass rule (proposed model, C3, seed means): coverage at least 0.85 on (i) the four liver cohorts pooled, (ii) MET500 liver biopsies,
(iii) MET500 other sites, with mean set size not above 6.9 on each. Fail is reported as a negative result.
Also reported, not rules: confident errors, TCGA primary coverage and size, and the same for C1 and C2.
The assumption to state in the paper: within a composition bin, real metastases are exchangeable with simulated mixtures. Metastatic
tumour cells differ from primaries, so coverage is an empirical claim checked on MET500 and the GEO cohorts, not a guarantee.
