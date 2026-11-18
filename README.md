# Training on tumour-normal mixtures reduces confident errors of RNA-seq tissue-of-origin classifiers on metastatic biopsies

Code for the manuscript of the same title (in preparation). The work trains tissue-of-origin classifiers on TCGA tumours with added tumour-normal mixtures and tests them on locked external liver cohorts, MET500, AURORA and other public data. Public data only.

Status: private working repository; the manuscript has not been submitted.

## What is here

- `run*_seed.py`, `run*_all.sh`: training and evaluation for each experiment (one seed per job; the `.sh` files loop over cohorts and seeds).
- `cp_lib.py`, `torch_lib.py`: conformal prediction and neural network helpers.
- `aggregate*.py`, `analysis*.py`: combine seeds and compute the reported numbers.
- `prep_*.py`: build the external cohorts from GEO.
- `fig_*.py`, `figstyle.py`: figure scripts.
- `RUN*_PLAN.md`: plans written before the corresponding analysis was run.
- `RUN*_RESULTS.md`: results and verdicts against those plans, including negative results.
- `NUMBERS_TRACE.md`: where each number in the manuscript comes from.
- `LIT_GAP_2026-11-14.md`: closest prior work and the gap.
- `INPUT_SHA256SUMS.txt`: checksums of the raw input files.

## Data (not included)

TCGA PanCanAtlas EB++ and GTEx expression (UCSC Toil recompute), MET500, and GEO series including GSE50760, GSE126078, GSE131418, GSE263321 and the AURORA data. The input files are large and are not stored here. `INPUT_SHA256SUMS.txt` lists the checksums for the files we used.

## Running

Python 3 with numpy, pandas, scipy, scikit-learn, PyTorch (CPU is enough) and matplotlib. Scripts were written with absolute paths (for example `/home/claude/liverlock`), so these need editing for another machine. Each training job needs about 3 GB of memory; running two at once on an 8 GB machine ran out of memory.

## Licence

No licence has been chosen yet.
