# Study Design and Decision Log

**Project:** Interpretable machine learning for ER status prediction from breast cancer gene expression
**Last updated:** 28 Dec 2026

## 1. Research question
Can a model trained on one breast cancer cohort predict ER status from gene expression,
and are the genes driving its predictions consistent across resampled training sets?

## 2. Data
| Role | Dataset | Platform | Samples used |
|---|---|---|---|
| Training | GSE42568 | Affymetrix HG-U133 Plus 2.0 (GPL570) | 101 tumours (67 ER+, 34 ER-) |
| External test | GSE7390 | Affymetrix HG-U133A (GPL96) | 198 tumours (134 ER+, 64 ER-) |

- GSE42568: 17 normal samples and 3 tumours without an ER label were excluded.
- Features: the 22,277 probes present on both platforms. Selecting probes by ID uses no expression values.
- Labels are clinical ER status as recorded in each GEO series.
- GSE2034 was considered and rejected as the external set because it has no ER status in its GEO metadata.

## 3. Preprocessing
1. Within-sample rank transformation (each sample uses only its own values).
2. Per-gene z-scoring. Inside cross-validation the scaler is fitted on the training fold only.
   For the external set, genes are z-scored using the external set's own unlabelled mean and
   standard deviation. This is transductive and is disclosed as such.
3. Feature selection (top-k by ANOVA F-statistic) is performed inside each training fold.

Rationale: PCA on raw values separated the two datasets almost completely (PC1 = 69%).
Ranking alone reduced this (PC1 = 29%) but the datasets stayed separated.
Adding per-dataset gene z-scoring made the datasets overlap while ER separation remained visible
(figures/pca_normalisation_check.png, figures/pca_batch_check.png). No labels were used to choose this.

## 4. Models and validation
- Models: logistic regression (L2), linear SVM, random forest, plus a single-probe ESR1 baseline (205225_at) and a majority-class dummy.
- Nested CV: outer 5-fold stratified, repeated 3 times (same splits for every model); inner 3-fold stratified for hyperparameter selection.
- Metrics: balanced accuracy and ROC-AUC. Hyperparameter grids were fixed before any results were seen.

## 5. Results so far (training set only, 15 outer folds)
| Model | Balanced accuracy | ROC-AUC |
|---|---|---|
| Dummy | 0.500 | 0.500 |
| ESR1 probe only | 0.739 | 0.795 |
| Logistic regression | 0.790 | 0.817 |
| Linear SVM | 0.797 | 0.821 |
| Random forest | 0.742 | 0.838 |

Differences between models are smaller than fold-to-fold variation (SD about 0.06-0.08),
so no model is claimed to be best.

**ESR1 ablation** (all 9 ESR1 probes removed, identical folds): changes in mean score ranged from
-0.003 to +0.005, within noise. Other genes carry equivalent information in this dataset.

**Feature stability** (100 stratified subsamples at 80%, top-20 genes per run):
| Method | Mean pairwise Jaccard | Probes in top-20 in >=50% of runs |
|---|---|---|
| Logistic regression coefficients | 0.102 | 2 |
| Univariate F-test | 0.253 | 10 |
| SHAP on random forest | 0.143 | 6 |

Removing ESR1 did not change stability in any method. Only TLE4 and HERC5 appeared in the saved
top-25 of all three methods.

## 6. Decisions and rationale
| Decision | Reason |
|---|---|
| Dropped GSE2034 as external set | No ER labels. An ESR1-threshold proxy reached balanced accuracy 0.749 on GSE42568, too noisy and circular for the ESR1 ablation. |
| Chose GSE7390 | Clinical ER labels, same platform family, class balance similar to training (68% vs 66% ER+). |
| Added per-dataset gene z-scoring | Ranking alone left the datasets separated in PCA. |
| Compared against ESR1-only baseline | Shows what the full 22k-gene models add. |
| Random forest for SHAP | SHAP on a standardised linear model would mostly duplicate its coefficients. |

## 7. External test protocol (specified before running on GSE7390)
1. Hyperparameters are chosen by inner CV on the full 101-sample training set only.
2. The external set is preprocessed as in Section 3.
3. The external test is run once. Reported: balanced accuracy, ROC-AUC, confusion matrix.
4. Results are reported as obtained. No model, setting or preprocessing step is changed afterwards.


## 8. Diagnostics already inspected
- External per-gene AUCs of 8 predefined marker genes (ESR1, GATA3, XBP1, TFF1, FOXA1, PGR, MLPH, ERBB2)
  were inspected (results/er_marker_aucs.csv). No model or setting was changed in response.
- Training AUCs for these markers were generally lower than external AUCs. This is consistent with
  noisier labels or sample quality in GSE42568 but has not been established.

## 9. Limitations
- Only 34 ER- training samples; single-fold estimates are noisy.
- CV folds and stability subsamples overlap, so reported spreads understate uncertainty
  and stability is overstated relative to new cohorts.
- SHAP is computed on about 21 held-out samples per subsample, which adds noise.
- The two cohorts differ clinically (GSE42568 includes node-positive tumours).
- Per-dataset z-scoring uses unlabelled external data.
- Feature importance indicates predictive signal only and does not imply biological causality.


## 10. External test results (GSE7390, n=198, run once on 28 Dec 2026)

Hyperparameters were chosen by inner CV on the training set (LogReg: C=0.001, k=500;
Linear SVM: C=0.001, k=500; random forest: min_samples_leaf=3, k=100). No setting was
changed after seeing these results. Full output: results/external_test_results.csv.

| Model | Balanced accuracy (95% bootstrap CI) | ROC-AUC (95% bootstrap CI) | Sensitivity (ER+) | Specificity (ER-) |
|---|---|---|---|---|
| Logistic regression | 0.785 (0.716-0.841) | 0.851 (0.785-0.902) | 0.836 | 0.734 |
| Linear SVM | 0.763 (0.691-0.823) | 0.834 (0.766-0.888) | 0.791 | 0.734 |
| Random forest | 0.792 (0.727-0.851) | 0.860 (0.798-0.910) | 0.896 | 0.688 |
| ESR1 probe only (205225_at) | 0.861 (0.803-0.914) | 0.901 (0.845-0.952) | 0.925 | 0.797 |

Observations:
- External balanced accuracy of the full models (0.76-0.79) is close to the CV estimate (about 0.79),
  and external AUC (0.83-0.86) is slightly higher than CV AUC (about 0.82).
- The single-probe ESR1 baseline scored higher than all three full models on both metrics.
  The bootstrap intervals overlap, so this has not yet been tested formally (see Section 11).
- Results with and without the nine ESR1 probes were identical for logistic regression and the
  random forest. This is consistent with those models never selecting an ESR1 probe,
  which is checked in Section 11.
- Specificity (0.69-0.73) is lower than sensitivity for all full models.

Notes on interpretation:
- The bootstrap intervals reflect only the finite size of the test set; they do not include
  variability from retraining on a different training sample, so they are optimistic.
- The ESR1 baseline was specified before the external test and was not tuned, but its external
  AUC (about 0.90) had been seen earlier in a diagnostic (Section 8).
- A possible explanation for the baseline outperforming the full models is that genes ranked
  highly in GSE42568 transfer less well than ESR1. This is a hypothesis and has not been tested.

## 11. Exploratory analyses after the external test (post hoc, not pre-specified)
Analyses in this section were added after seeing the external results and are exploratory.
- Paired bootstrap of the ESR1-baseline minus full-model difference on the external set.
- Check of which probes the models selected, including the rank of each ESR1 probe.

### Results of post hoc analyses (28 Dec 2026)

**Correction to Section 10.** The identical results with and without ESR1 probes were
initially attributed to the models never selecting an ESR1 probe. This holds only for the
random forest (k=100). Two ESR1 probes rank within the top 500 training probes by F-statistic
(215552_s_at, rank 105; 205225_at, rank 131) and were therefore available to logistic
regression and the SVM (k=500). Removing them changed external scores by <=0.004, so the
information is redundant across genes. ESR1 ranks 131st at best in GSE42568; the strongest probes
there were SMCO4, LYN, PLCG2, LYN (second probe) and SIRPA.

**Paired bootstrap (external set, 2000 resamples, baseline minus model).**
Balanced accuracy: LogReg +0.077 (0.026 to 0.128), SVM +0.099 (0.043 to 0.156),
random forest +0.070 (0.019 to 0.126). ROC-AUC: LogReg +0.051 (0.004 to 0.102),
SVM +0.068 (0.015 to 0.122), random forest +0.043 (-0.003 to 0.092).
Intervals reflect test-set sampling only, and no correction was applied for six comparisons.
(results/exploratory_paired_bootstrap.csv)

**Hypothesis (untested):** genes selected by F-statistic from 101 samples may overstate their
discriminative power in the training cohort, whereas the prior-knowledge marker ESR1 is not
subject to this selection effect.
