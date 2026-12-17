# Run 25 results (5 seeds; plan RUN25_PLAN.md, written 2026-12-16 before any output)

Inputs: the four GEO cohorts were rebuilt from GEO; all 8 data_locked14 files match INPUT_SHA256SUMS.txt byte for byte.

## A. Rerun (20 jobs, seeds 0 to 4 x 4 cohorts)
- Centroid baselines reproduce Supplementary Table 2 of v3 exactly. Neural models differ by at most 2.0 points (plain ensemble,
  MET500 liver confident errors 20.3 to 22.3). Selective prediction (A0 to A2) and the gated hybrid reproduce RUN24_RESULTS.md
  to within 0.5 points; both pre-stated rules are still NOT MET, as before.
- Coverage reconciliation (proposed, liver cohorts, one computation): coverage 41.0%, empty 58.9%, single correct 41.0%,
  single wrong 0.1%, two or more labels 0.0%. Coverage equals the single-correct share, so the v3 "41%" and "42%" were one
  quantity from two replicates; v4 quotes 41% for both.
- Patient bootstrap intervals for proposed against site-mixing centroid reproduce v3 exactly (8.8, 8.2 to 9.3; 6.5, 3.2 to 9.8;
  23.1, 16.4 to 29.9). Files: aggregate25.json, boot25.json, analysis.json.

## B. Expression-matched mechanism control (plain ensemble, crc159216 jobs)
L100 at 30% liver: full 63.5%, liver set neutralised 10.7%, uniform random 63.3%, liver-expression-matched 56.9%,
tumour-expression-matched 68.7%. Reduction against liver-matched sets 81% (rule: at least 50%): MET.
L50 53%, L200 96% (L200 matching weaker: matched-set liver rank 0.72 against 0.90). File: aggregate_mech25.json.

## C. Published tool: CUP-AI-Dx (released model, unchanged)
Reproduction rule (within 5 points of reported TCGA accuracy, 96.7% test / 98.5% cross-validation): MET (97.0% on 9,211 Toil
TCGA primaries; 708 of 791 genes present, rest set to the sample mean).
MET500 all 64.8% accuracy (proposed 75.0%); MET500 liver non-HCC 38.0% accuracy, 43.8% called LIHC; GSE50760 liver 15/18 LIHC;
GSE126078 liver 20/30 LIHC; arrays (outside design) 8% and 22% LIHC. File: cupai/cupai_results.json.

## Not done
GSE131418 and AURORA were not rerun (GSE131418 supplementary files are no longer at the recorded GEO paths; AURORA was outside
this plan), so Fig. 4, Fig. 6 and the locked-test numbers still come from the main replicate.
