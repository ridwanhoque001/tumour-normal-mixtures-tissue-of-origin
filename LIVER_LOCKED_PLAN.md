# Locked analysis plan: native-format liver metastasis test (run 14)

Written and committed before any expression data from the cohorts below were downloaded in native format.
Date: 2026-11-11 (America/Chicago). Author: Muhammad Ridwanul Hoque. Method: as frozen in FREEZE.md (tag freeze-2026-10-27), with no change.

## Purpose

The manuscript reports that classifiers trained on primary tumours call hepatocellular carcinoma (LIHC) for non-liver tumours biopsied from the liver, and that the proposed model (in-silico admixture with metastatic-site normal tissue plus mixup, ensemble of 5) reduces these calls. This plan tests that claim on colorectal cancer (CRC) liver metastases from studies never used to build or tune the method.

## Prior exposure (disclosed)

These studies are part of a published metastasis compendium. On 2026-11-10 a separate analysis in this project scored gene-centred copies of that compendium. Gene centring removes absolute expression, so those predictions carry no information about this method (see EXTERNAL_RESULT_DIAGNOSIS.md). That analysis did expose sample-level labels and biopsy sites, which are also public in GEO. No prediction from the frozen method of this plan has been made on any of these samples, and no setting below was chosen after seeing outcomes.

## Cohorts and files (native submitter-processed data)

| Study | Platform | File used | Samples analysed |
|---|---|---|---|
| GSE131418 | GPL15048 (Affymetrix custom, Merck) | series matrix values, probes mapped with the submitter's Entrez annotation file | metastases; primary set: liver |
| GSE159216 | GPL17586 (Affymetrix HTA 2.0) | series matrix values, probes mapped with the GPL17586 annotation | all (CRC liver metastases) |
| GSE18549 | GPL570 (U133 Plus 2.0), laser capture | series matrix values, GPL570 annotation | 96 study samples only (not the reprocessed GSE2109 / GSE12630 sets) |
| GSE50760 | GPL11154 RNA-seq | per-sample files in GSE50760_RAW.tar | liver metastases (primary set); primary CRC and normal colon (secondary) |
| GSE126078 | GPL16791 RNA-seq | per-sample files in GSE126078_RAW.tar | patient tumours only (no cell lines, no PDX); secondary |

Excluded: GSE147322 (same breast cancer group and cohort family as AURORA GSE209998, already used; overlap risk). Other compendium studies are not liver-relevant or too small.

## Preprocessing (fixed now)

- Microarrays: submitter-processed log2 values. Probes mapping to exactly one gene symbol are kept; probes for the same symbol are averaged within each sample. RNA-seq: submitter values (FPKM, TPM or counts) summed by gene symbol. No cross-sample normalisation, centring or batch correction of any kind.
- The representation is the frozen within-sample rank, which is unchanged by any monotone transform (log or linear scale give the same ranks).
- Gene universe: genes shared by TCGA EB++, MET500, Toil and the cohort, as in runs 7 to 9; the 2,000 genes are then selected on TCGA training patients. One model bank per study, seeds 0 to 4, trained exactly as run 9 (models retrained because the shared-gene universe changes with the cohort). If a study's universe has fewer than 4,000 genes it is still analysed, and the size is reported.
- Eligibility: tumour samples with a GEO site label. Liver set = site recorded as liver. Labels: CRC to COAD or READ; prostate to PRAD.

## Models compared

Primary: proposed (5-member) against a matched plain ensemble of 5 MLPs (ens_mlp). Also reported: single MLP, mixup, generic admixture, logistic regression.

## Endpoints

1. Primary: false LIHC call rate, the share of CRC liver metastases whose top-1 prediction is LIHC; proposed versus ens_mlp, paired difference.
2. Secondary: colorectal accuracy (top-1 in COAD or READ); confident errors (LAC 90% set with one wrong label); calls of LIHC or CHOL; per-study results; non-liver CRC metastases (GSE131418 lung, GSE18549); GSE50760 primaries and normal colon (LIHC calls in primaries as a negative control); GSE126078 prostate accuracy and liver-biopsy LIHC calls.
3. Replication: the separately trained protocol-v1 model bank (TCGA normals, training-only genes; frozen checkpoints in external_compendium/frozen_models), organ_admix_mixup against plain, same samples, using its own frozen evaluator transform.

## Statistics

Per seed, then averaged over seeds 0 to 4 for each sample. Patients are the unit: samples from the same patient are averaged within patient. Paired patient bootstrap, 10,000 resamples, stratified by study for pooled estimates; 95% percentile intervals; two-sided P from the bootstrap. Each study is also reported alone. No multiplicity adjustment for secondary endpoints, which are descriptive.

## Decision rule

Supported if the pooled false LIHC rate is lower for proposed than ens_mlp with a 95% interval excluding zero. Any result, including a null or reversed one, is reported in the manuscript.
