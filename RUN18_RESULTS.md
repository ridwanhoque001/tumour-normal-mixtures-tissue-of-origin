# Run 18 results (5 seeds; rules in RUN18_PLAN.md)

## Neutralising data-defined liver gene sets (plain ensemble; mean ± SD over seeds)
| Set | f | Full model | Liver set neutralised | 100 random sets | Reduction vs random |
|---|---|---|---|---|---|
| L50 | 0.3 | 0.701 ± 0.082 | 0.341 ± 0.076 | 0.708 ± 0.081 | 52% |
| L100 | 0.3 | 0.701 ± 0.082 | 0.140 ± 0.038 | 0.729 ± 0.078 | 81% |
| L200 | 0.3 | 0.701 ± 0.082 | 0.037 ± 0.010 | 0.787 ± 0.070 | 95% |
| L50 | 0.5 | 0.897 ± 0.048 | 0.613 ± 0.098 | 0.901 ± 0.047 | 32% |
| L100 | 0.5 | 0.897 ± 0.048 | 0.332 ± 0.073 | 0.910 ± 0.044 | 63% |
| L200 | 0.5 | 0.897 ± 0.048 | 0.097 ± 0.028 | 0.933 ± 0.036 | 90% |
Proposed model: false LIHC 0.3% (f = 0.3) and 0.6% (f = 0.5) before neutralising; nothing left to remove.

## Attribution
- Plain ensemble: median Jaccard of top-50 genes across seed pairs 0.09 (range 0.04 to 0.22).
- 74% of the 5-seed consensus top-50 genes lie in L200.
- Consensus top 20 (plain): CFTR CFHR2 APOA1 C8G UGT2B4 APCDD1L CYP2E1 HFE2 ITIH4 APOC2 CRYAB ITIH2 F2 ITIH3 AHSG VTN APOC1 AREG UGT2B10 CYP4A11.

## Reading against the pre-stated rules
- Reproducible gene-level attribution (Jaccard >= 0.4): NOT MET (0.09). Which single genes rank highest changes from seed to seed.
- Programme claim (>= 60% of consensus top-50 in L200 AND L100 halves false LIHC at f = 0.3): MET (74%; 81% reduction).
- Interpretation: the error is driven by a broad, redundant hepatocyte programme (plasma proteins, complement, apolipoproteins,
  UGT and CYP enzymes), not by a few genes. Individual gene rankings are not stable and the paper should not name a short gene list as "the cause".
  Gene names in figures come from the 5-seed consensus and are labelled as examples of the programme.
