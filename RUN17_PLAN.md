# Run 17 plan: controlled mechanism study (written 2026-11-12, before any output)

Question. Why do plain models call non-liver tumours "liver", and why does admixture training stop it?

Design (held-out TCGA test patients only; GTEx donors not used in training):
 1. Mixture grid: each held-out test tumour is mixed with held-out GTEx liver (and, as controls, spleen, lung, muscle)
    at normal fraction f in {0, .1, .2, .3, .4, .5, .6, .7}, re-ranked, scored by plain ensemble, generic admixture, proposed.
    Outcome: false-LIHC call rate (non-LIHC tumours) and confident-error rate versus f, per model, 5 seeds.
 2. Marker ablation: remove ALB, the APO family, SERPINA1, FGB, FGA, TF, AHSG from the input and repeat 1 (liver mixtures).
    Models are retrained without these genes for the ablated arm (same seeds).
 3. Specificity check: same ablation with matched random gene sets of equal size (100 draws, evaluated only, no retraining).

Pre-stated reading rules (no post hoc changes):
 - Mechanism supported only if the plain ensemble's false-LIHC rate rises with f for liver mixtures but not for control normals,
   AND falls by at least half after marker removal relative to random removal.
 - If the curves for plain and proposed models do not separate at f >= 0.3, we report that the benefit is not explained by contamination.
 - All outcomes are reported whether or not they support the story.

Not claimed: any clinical use, any result on cancers of unknown primary.

## Amendment 1 (2026-11-12, before any run17 output exists)
Step 3 as written compared a retrained arm with an evaluation-only arm, which is not like for like. Refinement:
 - Arm I (imputation): on the trained models, set the marker genes' input ranks to the training mean, versus 100 random gene sets of equal size
   (drawn from the 2,000 input genes, markers excluded); false-LIHC rate on 30% and 50% liver mixtures. This is the comparison used by the "at least half" rule.
 - Arm R (retrain): retrain plain and proposed ensembles with the marker genes excluded from the gene universe; reported alongside, not used for the rule.
 - Universe is now TCGA, MET500 and Toil genes only (the earlier cohort-specific gene filter is dropped); numbers will not match run 14 to 16 exactly.
 - Marker list fixed now: ALB, APOA1, APOA2, APOA5, APOB, APOC1, APOC2, APOC3, APOH, APOM, SERPINA1, FGA, FGB, FGG, TF, AHSG, TTR, HP, ORM1, ORM2, RBP4, TAT, CYP2E1.
 - Non-LIHC tumours = all held-out test tumours whose label is not LIHC; false-LIHC = argmax equals LIHC.
