# Run 25 plan: five-seed rerun for the npj Precision Oncology revision (written 2026-12-16, before any run 25 result was read)

Purpose: regenerate the per-seed outputs lost from the cloud workspace, so that every number in manuscript v4 traces to one
set of files that is deposited with the code. No model, split, threshold or rule changes from run 24.

Inputs: the four locked cohorts rebuilt with prep_cohorts.py from GEO on 2026-12-16; all eight data_locked14 files match
INPUT_SHA256SUMS.txt byte for byte. GSE131418 (crc131418) is not rebuilt: its GEO supplementary files are no longer at the
recorded paths, and it is not one of the four run 24 cohorts. TCGA, MET500 and Toil inputs as in run 24.

## A. Rerun (seeds 0 to 4 x crc50760, crc18549, crc159216, prad126078)
run25_seed.py is run24_seed.py with two changes that do not alter any run 24 output: the plain-ensemble networks are kept in
memory, and an optional block (part B) writes a separate *_mech.json. The crc50760 seed 0 job was started with run24_seed.py
itself before run25_seed.py existed; its outputs are the same quantities.
All run 24 analyses (aggregate tables, selective prediction A0 to A2, gated hybrid) are recomputed from these files with the
run 24 rules. Differences from the reported run 24 values will be reported as they are, not tuned away.

Coverage reconciliation (manuscript reports "coverage 41%" in the text and 41.7 in Supplementary Table 2, and "single correct
label 42%"): from the same files we compute, for the pooled 356 liver-cohort samples per seed and then the seed mean,
(i) coverage, (ii) share of empty sets, (iii) share of single correct sets, (iv) share of single wrong sets, (v) share of sets
with two or more labels. The text and tables will quote these five numbers from one computation, rounded once.

## B. Expression-matched mechanism control (plain ensemble, seeds 0 to 4, run in the crc159216 jobs)
Run 18 compared neutralising the top 50, 100 or 200 liver-specific genes with 100 uniformly random gene sets. A reviewer can
argue that liver-specific genes are simply highly expressed in liver, so any highly expressed set would do as much.
Controls, 100 sets each, drawn from genes outside L200: (a) uniform random, as in run 18; (b) matched gene by gene on the decile
of mean within-sample rank in GTEx liver (training donors); (c) matched on the decile of mean rank in training tumours.
Same 300 non-LIHC test tumours mixed with 30% or 50% held-out GTEx liver; outcome = share called LIHC.
Pre-stated rule: the programme claim survives if neutralising L100 at f = 0.3 lowers false LIHC by at least half relative to
the mean of the liver-expression-matched sets (seed means). Otherwise the text will say that part of the effect is explained by
expression level in liver.

## C. Published-tool comparison
Candidate: CUP-AI-Dx (Zhao et al., EBioMedicine 2020), which releases a trained model. It will be run unchanged on MET500 and
the liver cohorts only if the released model and its expected input (gene list, scaling) can be obtained and reproduced on TCGA
test tumours to within 5 points of its reported accuracy. If not, the comparison is reported as not feasible, with the reason,
and the existing literature baselines (Spearman centroid after refs 22 and 24) remain the comparators.

## D. Figures
Redrawn from run 25 files: Arial-compatible font (Liberation Sans), individual seed points on bar charts, "plain ensemble"
naming, risk-coverage curves as a main panel. No figure value is typed by hand.
