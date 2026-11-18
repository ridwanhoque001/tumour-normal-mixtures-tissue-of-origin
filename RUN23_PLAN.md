# Run 23 plan: lymph node background, and is the lost coverage tumour-intrinsic? (written 2026-11-14, before any run23 output)

Cohort: AURORA (GSE209998), seeds 0 to 4, everything else as run 22.

## Experiment A: real normal lymph node in the admixture pool
GTEx has no lymph node. We add 7 sentinel lymph nodes from GSE263321 (FFPE bulk RNA-seq, "Sentinal lymph node" phenotype; counts
summed by symbol, upper-quartile scaled to 1000 as in EB++). Caveat to report: sentinel nodes come from cancer patients and are
assumed tumour-free; FFPE and a different pipeline. The 7 profiles are replicated to the median per-tissue count of the site pool.
 - proposed_ln: proposed model trained with the site pool plus lymph node. Also a lymph node option in the composition estimator.
 - Endpoints: MET500 lymph node biopsies (101) and AURORA lymph node metastases (11): accuracy, confident errors, C0 coverage;
   share of lymph node biopsies whose estimated background is lymph node.
 - Pre-stated reading: lymph node background "helps" if, for MET500 lymph nodes, C0 coverage rises by at least 5 points OR confident
   errors fall by at least half, with accuracy no more than 2 points lower; AND TCGA accuracy and MET500 liver accuracy fall by no
   more than 1 point. Otherwise reported as no benefit.

## Experiment B: primary-plus-normal "twins"
For every AURORA metastasis at a mappable site (liver, brain, lung or pleura, lymph node, skin) whose patient has a breast primary,
we build a twin: the patient's own primary mixed in linear space with held-out normal tissue of the metastasis site (GTEx donors not
used for training; lymph node from GSE263321), at the normal fraction estimated from the metastasis itself (5 normal draws per twin).
The twin has the metastasis's estimated composition but the primary's tumour cells.
 - Compared for each model (plain, proposed, proposed_ln): probability of the true class and C0 coverage for primary, twin, metastasis.
 - Pre-stated reading (proposed model, patients as units, seed means, bootstrap 95% CI over patients):
   "intrinsic change supported" if coverage(twin) minus coverage(metastasis) is at least 0.15 and P(true | twin) minus
   P(true | metastasis) is at least 0.10, with the CI of the probability difference excluding 0.
   "composition explains it" if the twin loses as much as the metastasis (difference below 0.05 in both).
   Anything else is reported as mixed.

## Amendment 1 (before the full run; data handling only)
GSE263321's gene-symbol column is blank for some rows and the file lists only about 22,000 expressed genes. Genes are mapped from
Ensembl IDs with HGNC (symbol column as fallback). 43% of the 2,000 model genes are present; the absent ones are mostly genes with
low expression in lymphoid tissue (mean log2 expression in GTEx spleen -3.7 for absent against -0.1 for present genes; 40 of 1,142
absent genes are clearly expressed in spleen). Absent genes are set to 0, which is what "not detected" means. Reported as a limitation.
