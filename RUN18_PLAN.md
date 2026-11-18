# Run 18 plan: is the false liver call driven by a hepatocyte programme? (written 2026-11-14, before any run18 output)

Motivation: run 17 seed-0 attribution put hepatocyte plasma-protein genes (CFHR2, APCS, CRP, PLG, ITIH1, C8A/B) at the top,
and only 3 of 20 were in the prespecified 23-gene marker list, which explained little when removed.

Design (seeds 0 to 4, same splits and training as run 17; plain ensemble and proposed model):
 1. Attribution: for 300 held-out non-LIHC tumours mixed with 30% held-out GTEx liver, drop in P(LIHC) when each input gene is set to its training mean.
 2. Liver programme defined WITHOUT the attribution, from GTEx donors used for training only: liver-specificity score =
    mean within-sample rank in liver minus the highest mean rank in any other GTEx tissue. Sets L50, L100, L200 = top genes by this score.
 3. Neutralise L50, L100, L200 (set to training mean) versus 100 random equal-size sets; false-LIHC at 30% and 50% liver.

Pre-stated rules:
 - Reproducible attribution: median pairwise overlap (Jaccard) of top-50 genes across seeds >= 0.4.
 - Programme claim: at least 60% of the seed-consensus top-50 attribution genes fall in L200, AND neutralising L100 lowers
   false-LIHC by at least half relative to the mean of random sets, at f = 0.3. Otherwise we report the programme as partial.
 - Gene names in the paper and graphical abstract come from the 5-seed consensus, not seed 0.
