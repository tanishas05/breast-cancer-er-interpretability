# Interpretable ML for ER status prediction from breast cancer gene expression

I trained models on one breast cancer cohort to predict oestrogen receptor (ER) status from microarray expression, tested them once on an independent cohort, and checked how stable the "important" genes are across resampled training sets. The main aim was to see whether the predictions are reliable and whether the explanations are, not only to get a good accuracy.

Author: Tanisha Sharma | Status: experiments complete, report in progress | Last updated: 28/12/2026

## Research question
Can models trained on one breast cancer cohort predict clinical ER status in an independent cohort, and are the genes driving those predictions consistent across resampled training sets?

## Main findings
All numbers are in `results/` and the decision log is in `notes/design.md`. The external set was used once.

1. **The models transferred, but a single gene transferred better.** 
On the external cohort (GSE7390, n = 198) the three models using about 22,000 probes reached balanced accuracy 0.76 to 0.79 and ROC-AUC 0.83 to 0.86, close to their cross-validated scores. A single untuned ESR1 probe (205225_at) reached 0.861 balanced accuracy and 0.901 AUC. In a paired bootstrap (which covers test-set sampling only) the baseline was ahead on balanced accuracy for all three models. For ROC-AUC the gap was clear for the SVM, borderline for logistic regression, and its interval included zero for the random forest.
2. **The full models cannot be separated from each other.** 
In cross-validation on 101 tumours their scores differ by less than the fold-to-fold spread (SD about 0.06 to 0.08).
3. **Removing all nine ESR1 probes changed nothing measurable** 
(score changes of 0.005 or less), so other genes carry equivalent information in this dataset.
4. **Top-gene lists are unstable.** 
Over 100 subsamples the mean pairwise Jaccard similarity of top-20 lists was 0.10 (logistic regression coefficients), 0.25 (univariate F-test) and 0.14 (SHAP on a random forest). Only TLE4 and HERC5 appeared in the saved top 25 of all three methods.

| Model | CV balanced accuracy | CV ROC-AUC | External balanced accuracy | External ROC-AUC |
|---|---|---|---|---|
| Dummy (majority class) | 0.500 | 0.500 | n/a | n/a |
| ESR1 probe only | 0.739 | 0.795 | 0.861 | 0.901 |
| Logistic regression | 0.790 | 0.817 | 0.785 | 0.851 |
| Linear SVM | 0.797 | 0.821 | 0.763 | 0.834 |
| Random forest | 0.742 | 0.838 | 0.792 | 0.860 |

Cross-validation values are means over 15 overlapping outer folds. External 95% bootstrap intervals are in
`results/external_test_results.csv`.

## Data
| Role | Dataset | Platform | Samples used |
|---|---|---|---|
| Training | GEO GSE42568 | Affymetrix HG-U133 Plus 2.0 | 101 tumours (67 ER+, 34 ER-) |
| External test | GEO GSE7390 | Affymetrix HG-U133A | 198 tumours (134 ER+, 64 ER-) |

- GSE42568: 17 normal samples and 3 tumours without an ER label were excluded. According to the GEO record, ER status was measured by enzyme immunoassay (positive above 200 fmol/g protein), biopsies were taken before treatment, and the cohort includes node-positive tumours.
- GSE7390: 198 node-negative, systemically untreated patients from a multicentre series. ER status was obtained from the cohort's clinical annotations. The exact assay and positivity threshold require confirmation from the original study.
- Features: the 22,277 probes present on both platforms.
- GSE2034 was considered and rejected as the external set because its GEO record has no ER status.

Raw data are downloaded from GEO and are not stored in this repository.

## Methods
- **Preprocessing:** within-sample rank transform, then per-gene z-scoring. Inside cross-validation, scaling and feature selection (ANOVA F-test, top k) are fitted on the training folds only. The external set is z-scored with its own unlabelled mean and standard deviation, which is transductive (see Limitations). PCA before and after is in `figures/`.
- **Models:** L2 logistic regression, linear SVM, random forest, a majority-class dummy and a single-probe ESR1 baseline.
- **Validation:** nested cross-validation (outer 5-fold stratified, repeated 3 times, the same splits for every model; inner 3-fold for hyperparameters). Metrics are balanced accuracy and ROC-AUC. Grids were fixed before seeing results.
- **Stability:** 100 stratified 80% subsamples; the top 20 genes per run from logistic regression coefficients, the F-test and SHAP on a random forest; mean pairwise Jaccard and selection frequency.
- **External test:** hyperparameters chosen by inner CV on the training data only, then one run on GSE7390.
- Analyses done after seeing the external results are labelled as post hoc in `notes/design.md`.

## Repository structure
    src/        scripts (run in the order below)
    results/    CSV outputs (CV scores, external results, stability tables)
    figures/    figures
    notes/      design.md (decision log), literature.md
    data/       created locally, not tracked

## How to reproduce
Developed with Python 3.14 on macOS.

    python3 -m venv venv
    source venv/bin/activate
    pip install -r requirements.txt

Download the two GEO series (HTTPS with curl was more reliable than GEOparse's FTP download for me):

    mkdir -p data results figures
    curl -L -o data/GSE42568_family.soft.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42568/soft/GSE42568_family.soft.gz
    curl -L -o data/GSE7390_family.soft.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE7nnn/GSE7390/soft/GSE7390_family.soft.gz
    gunzip -t data/GSE42568_family.soft.gz && gunzip -t data/GSE7390_family.soft.gz && echo "files OK"

Then run, in order:

    python src/load_data.py             # parse both series, save expression and phenotype tables
    python src/prepare_data.py          # align probes, rank-normalise, save matrices
    python src/get_esr1_probes.py       # list all ESR1 probes on the platform
    python src/cv_compare.py            # nested CV and baselines
    python src/cv_ablation.py           # ESR1 ablation
    python src/stability_logreg.py      # stability: coefficients
    python src/stability_univariate.py  # stability: F-test
    python src/stability_shap_rf.py     # stability: SHAP
    python src/compare_stability.py     # cross-method comparison
    python src/external_test.py         # external test (run once)
    python src/exploratory_checks.py    # post hoc checks
    python src/make_figures.py          # figures

Diagnostic scripts used along the way: `check_labels.py`, `check_esr1.py`, `check_esr1_threshold.py`,
`check_gse7390.py`, `check_batch.py`, `check_er_markers.py`, `cv_logreg.py`.
Some runs take 10 to 30 minutes (random forest and SHAP).

## Limitations
- Only 34 ER-negative training samples, so single-fold scores are noisy.
- CV folds and stability subsamples overlap, so the reported spreads are not confidence intervals and
  stability is overstated relative to a new cohort.
- Bootstrap intervals on the external test cover test-set sampling only, not variability from retraining.
- The two cohorts differ: GSE42568 includes node-positive and later-treated patients and uses an EIA cut-off, while GSE7390 is node-negative and untreated, and its ER assay is not yet confirmed.
- Training-set marker AUCs were generally lower than external ones, which is consistent with noisier labels or sample quality in GSE42568. This has not been established.
- Per-dataset z-scoring of the external set uses its unlabelled values (transductive).
- SHAP was computed on about 21 held-out samples per subsample.
- The ESR1 ablation removed ESR1 probes but not correlated markers such as GATA3, so it does not test whether ER status can be predicted without the ER axis.
- Feature importance shows predictive signal only, not causation. Bulk expression mixes tumour and immune/stromal signal.
- The external AUC of the ESR1 baseline (about 0.90) was seen in a diagnostic before the external test (the baseline itself was specified in advance and not tuned).

## References
- Clarke C, et al. Correlating transcriptional networks to breast cancer survival: a large-scale
  coexpression analysis. Carcinogenesis 2013;34(10):2300-2308. doi:10.1093/carcin/bgt208 (GSE42568)
- Desmedt C, et al. Strong time dependence of the 76-gene prognostic signature for node-negative breast cancer patients in the TRANSBIG multicenter independent validation series. Clin Cancer Res 2007;13(11):3207-3214. doi:10.1158/1078-0432.CCR-06-2765 (GSE7390)
- Wang Y, et al. Gene-expression profiles to predict distant metastasis of lymph-node-negative primary breast cancer. Lancet 2005;365:671-679. (GSE2034, considered and not used)
- Bastani M, et al. A machine learned classifier that uses gene expression data to accurately predict estrogen receptor status. PLoS ONE 2013;8(12):e82144.
- Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics 2006;7:91.
- Ambroise C, McLachlan GJ. Selection bias in gene extraction on the basis of microarray gene-expression data. PNAS 2002;99:6562-6566.
- Kalousis A, Prados J, Hilario M. Stability of feature selection algorithms: a study on high-dimensional spaces. Knowl Inf Syst 2007;12:95-116.
- Lundberg SM, Lee S-I. A unified approach to interpreting model predictions. NeurIPS 2017.
- Ali HR, et al. Patterns of immune infiltration in breast cancer and their clinical implications: a gene-expression-based retrospective study. PLoS Med 2016;13(12):e1002194.