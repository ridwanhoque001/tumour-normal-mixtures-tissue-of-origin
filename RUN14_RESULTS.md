# Run 14: native-format liver metastasis test, results

Date: 2026-11-11. Plan: LIVER_LOCKED_PLAN.md (commit d9a84d0, 17:29, before any download). Code committed before scoring (003b760, a362cd6, replication script before its run). Input checksums: INPUT_SHA256SUMS.txt.

## Primary endpoint (as planned): false LIHC calls in colorectal cancer liver metastases, 410 patients, 4 studies

| Model | False LIHC calls | 95% CI |
|---|---:|---|
| Plain ensemble of 5 | 16.2% | 13.6 to 18.9 |
| Single MLP | 15.8% | 13.5 to 18.1 |
| Mixup only | 18.5% | 15.9 to 21.1 |
| Generic-normal admixture | 2.5% | 1.3 to 4.0 |
| Proposed | 2.5% | 1.2 to 4.1 |

Proposed minus plain ensemble: -13.7 points (95% CI -16.1 to -11.3; P < 0.0002; patient bootstrap, 10,000 resamples, stratified by study). Correct colorectal call: 33.2% for the plain ensemble, 49.5% for proposed (+16.3, CI 13.7 to 18.9). Confident errors: 19.4% against 0.4% (-19.0, CI -21.4 to -16.7).

## One study is not informative (disclosed deviation from interpretation, not from the plan)

GSE131418 (196 of the 410 patients) is a probe-level custom array (GPL15048) with many probes per gene that disagree strongly (the five GAPDH probes average 2.6 to 11.9). Averaging probes as planned gives matrices in which all 256 samples are called LGG by every model and every seed, so accuracy is 0% for all models and false LIHC calls are 0% for all models. It is reported in the primary pooled numbers above because the plan required it. A post hoc sensitivity analysis (not in the plan; chosen after seeing this failure; the reason is the single-class output, not any model contrast) excludes it:

| Model | False LIHC calls (214 patients, 3 studies) |
|---|---:|
| Plain ensemble of 5 | 31.0% (26.2 to 36.1) |
| Generic-normal admixture | 4.8% (2.5 to 7.5) |
| Proposed | 4.9% (2.3 to 7.8) |

Proposed minus plain: -26.2 points (CI -30.9 to -21.6). Correct colorectal call 63.6% against 94.8%. Confident errors 13.2% against 0.8%.

## Per study (proposed vs plain ensemble, false LIHC calls)

| Study | n patients | Plain | Proposed |
|---|---:|---:|---:|
| GSE50760 (RNA-seq) | 18 | 78.9% | 5.6% |
| GSE18549 (U133 Plus 2, laser capture) | 25 | 14.4% | 0.0% |
| GSE159216 (HTA 2.0) | 171 | 28.4% | 5.5% |
| GSE131418 (custom array) | 196 | not informative | not informative |

## Controls

- GSE50760 primary colorectal tumours: no model calls LIHC (0%); proposed 100% correct.
- GSE50760 normal colon: no LIHC calls for any model.
- Non-liver colorectal metastases (lung, ovary and others, 70 patients): no LIHC calls for plain or proposed (mixup 5.4%); accuracy not informative (dominated by GSE131418).

## Second tissue: prostate cancer metastases (GSE126078, patient tumours only, 55 patients)

Liver metastases (29 patients): false LIHC calls 68.6% plain ensemble, 33.1% generic admixture, 6.2% proposed; correct prostate call 23.1% against 69.0%. All metastases: 25.0% against 1.5% false LIHC calls; correct 63.8% against 82.9%.

## Replication with the protocol-v1 bank (TCGA normals, training-only genes), all 10 checkpoints match the bank's own checksum record

CRC liver, 410 patients: false LIHC calls 21.0% (plain) against 1.4% (organ admixture plus mixup); difference -19.5 points (CI -22.6 to -16.6). GSE131418 fails identically (all LGG). Per study: GSE50760 78.9% against 11.1%; GSE18549 23.2% against 0.0%; GSE159216 38.6% against 2.3%. Prostate liver metastases: 69.3% against 2.1%.

## What this does and does not show

- Supported: in colorectal and prostate cancers biopsied from the liver, models trained on primary tumours alone label many as hepatocellular carcinoma; training on tumour-normal mixtures removes most of these false calls, in three independent colorectal studies on three platforms and in prostate, and in two separately built model banks.
- Not supported: that the metastatic-site-specific normal pool matters. Generic-normal admixture has the same false LIHC rate (2.5% against 2.5%). Mixup alone does not help (18.5%). The advantage of the proposed model over generic admixture is in confident errors (0.4% against 19.8% overall; 0.8% against 2.4% without GSE131418), not in LIHC calls.
- Limits: three informative colorectal studies, one with 18 patients; liver set only (no independent non-liver site with usable data); GSE131418 not usable; known-origin tumours, not cancers of unknown primary; the studies were part of a compendium whose centred copies were scored on 2026-11-10 (disclosed in the plan; those predictions carry no information on this method).
