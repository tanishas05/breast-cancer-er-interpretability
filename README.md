
## Repository structure
    src/        scripts (run in the order below)
    results/    CSV outputs (CV scores, external results, stability tables)
    figures/    figures used in the report
    notes/      design.md (decision log), literature.md, gene_notes.md
    data/       created locally, not tracked

## How to reproduce
Developed with Python 3.14 on macOS. Create an environment and install the requirements:

    python3 -m venv venv
    source venv/bin/activate
    pip install -r requirements.txt

Download the raw GEO files. If GEOparse's FTP download fails with a size mismatch, use curl over HTTPS:

    mkdir -p data results figures
    curl -L -o data/GSE7390_family.soft.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE7nnn/GSE7390/soft/GSE7390_family.soft.gz
    python src/load_data.py

(`src/load_data.py` downloads GSE42568 itself; list GSE7390 there as the second dataset.)

Then run, in order:

    python src/prepare_data.py          # align probes, rank-normalise, save matrices
    python src/get_esr1_probes.py       # list all ESR1 probes on the platform
    python src/cv_compare.py            # nested CV + baselines
    python src/cv_ablation.py           # ESR1 ablation
    python src/stability_logreg.py      # stability: coefficients
    python src/stability_univariate.py  # stability: F-test
    python src/stability_shap_rf.py     # stability: SHAP
    python src/compare_stability.py     # cross-method comparison
    python src/external_test.py         # external test (run once)
    python src/exploratory_checks.py    # post hoc checks
    python src/make_figures.py          # report figures

Diagnostic scripts used along the way: `check_labels.py`, `check_esr1.py`, `check_esr1_threshold.py`,
`check_gse7390.py`, `check_batch.py`, `check_er_markers.py`, `cv_logreg.py`.
Several runs take 10-30 minutes (random forest and SHAP).

## Limitations
- Only 34 ER-negative training samples; single-fold scores are noisy.
- CV folds and stability subsamples overlap, so reported spreads are not confidence intervals and
  stability is overstated relative to a new cohort.
- Bootstrap intervals on the external test cover test-set sampling only, not variability from retraining.
- Training-set marker AUCs were generally lower than external ones, consistent with noisier labels or
  sample quality in GSE42568. This has not been established.
- Per-dataset z-scoring of the external set uses its unlabelled values (transductive).
- The cohorts differ clinically (GSE42568 includes node-positive tumours).
- SHAP was computed on about 21 held-out samples per subsample.
- Feature importance indicates predictive signal only, not causation. Bulk expression mixes tumour and
  immune/stromal signal.
- The ESR1 single-probe baseline's external AUC was seen in a diagnostic before the external test
  (the baseline itself was pre-specified and untuned). Post hoc analyses are labelled as such in
  `notes/design.md`.

## References
- Wang Y, et al. Gene-expression profiles to predict distant metastasis of lymph-node-negative primary
  breast cancer. Lancet 2005;365:671-679. (GSE2034, considered, not used)
- Desmedt C, et al. [verify journal, year] (GSE7390).
- [GSE42568 citation: copy from the GEO page.]
- Bastani M, et al. A machine learned classifier that uses gene expression data to accurately predict
  estrogen receptor status. PLoS ONE 2013;8(12):e82144.
- Kalousis A, Prados J, Hilario M. Stability of feature selection algorithms: a study on high-dimensional
  spaces. Knowl Inf Syst 2007;12:95-116.
- Lundberg SM, Lee S-I. A unified approach to interpreting model predictions. NeurIPS 2017.


