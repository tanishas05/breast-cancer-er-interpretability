# Literature notes

Status: first draft, 28 Dec 2026. 

Format for each entry: what they did / what they found / what it means for my design.

---

## 1. Data sources

### Clarke et al. 2013, Carcinogenesis 34(10):2300-2308, doi:10.1093/carcin/bgt208

- **What they did:** weighted gene coexpression network analysis across 2,342 breast cancer samples from 13 microarray studies, relating coexpressed gene modules to clinical variables and survival.GSE42568 (104 tumours, 17 normal breast samples, GPL570) was deposited by the first author.
- **What the GEO record says:** biopsies were taken before tamoxifen or chemotherapy. ER status was measured by enzyme immunoassay (EIA), positive above 200 fmol/g protein. 67 ER+, 34 ER-, 3 missing. 45 tumours were node-negative and 59 node-positive. 69 women later received tamoxifen and 50 received chemotherapy (treatment data missing for 9).
- **What it means for my design:** my training labels are EIA-based, not IHC. The cohort contains node-positive and later-treated patients, unlike the external cohort, so the two cohorts differ clinically (goes in limitations). The paper is about coexpression networks, not ER prediction, so it only belongs in the Data section.

### Desmedt et al. 2007, Clin Cancer Res 13(11):3207-3214, doi:10.1158/1078-0432.CCR-06-2765

- **What they did:** TRANSBIG multicentre independent validation of the 76-gene prognostic signature
  from Wang et al. Frozen samples from 198 node-negative, systemically untreated patients were profiled at the Bordet Institute, blinded to clinical data and independently of Veridex. A conference abstract of the same work reports that 198 of 302 patients from the initial validation set were usable (83 had too little RNA, 21 failed quality control).
- **What they found:** the signature's prognostic value was strongly time-dependent (see the title). I have not used the survival results.
- **What it means for my design:** this is GSE7390, my external test set (Affymetrix U133A). The series is multicentre (the GEO table has a hospital column), so ER labels may come from different centres.

### Wang et al. 2005, Lancet 365:671-679, doi:10.1016/S0140-6736(05)17947-1

- **What they did:** profiled 286 node-negative, untreated patients on U133A arrays. A 115-tumour training set gave a 76-gene signature, tested on 171 patients. ER-positive and ER-negative tumours were analysed separately.
- **What they found:** the signature predicted distant metastasis within 5 years, with 93% sensitivity and 48% specificity in the test set.
- **What it means for my design:** GSE2034 is this cohort. Its GEO metadata only has a bone-relapse column and no ER status, so I rejected it as the external set. An ESR1-threshold proxy reached only 0.749 balanced accuracy on GSE42568, which was too noisy to use as ground truth.

---

## 2. ER status prediction from expression

### Bastani et al. 2013, PLoS ONE 8(12):e82144, doi:10.1371/journal.pone.0082144

- **What they did:** trained a machine-learned classifier on microarray data from 176 frozen breast tumours, with ER status from standardised immunohistochemistry.
- **What they found:** a three-gene classifier reached about 93% cross-validated accuracy and above 90% on independent validation sets, including some on other platforms.
- **What it means for my design:** ER status is easy to predict from very few genes, so high accuracy alone is not an interesting result. This is why I compared the full models with a single-probe ESR1 baseline and ran the ESR1 ablation. It is also my main related work.

### Oncotarget 2017;8:77341-77359, "Gene expression information improves reliability of receptor status in breast cancer patients", doi:10.18632/oncotarget.20474

- **What they did:** curated expression and clinical data from 2,880 patients to see whether expression can improve receptor status determination.
- **What they report:** IHC-based receptor status can be wrong, and for ER+ labels up to about 20% may be misclassified according to literature they cite. They give 205225_at as the ESR1 probe on the U133A Plus 2.0 platform, and GSE42568 is among their datasets.
- **What it means for my design:** supports using 205225_at as the baseline probe and gives background for label noise in the discussion. Their table describes receptor status as IHC-based, while the GEO record for GSE42568 says EIA, so I should not copy their wording about the labels.

---

## 3. Validation methodology

### Varma and Simon 2006, BMC Bioinformatics 7:91, doi:10.1186/1471-2105-7-91

- **What they did:** simulation and real-data study of what happens when CV is used both to tune a classifier and to estimate its error.
- **What they found:** the error estimate from the tuned classifier is significantly biased, and the bias can be large. Nested CV gives an almost unbiased estimate. They also stress that feature selection and parameter tuning must happen inside the loop, on the data not left out.
- **What it means for my design:** this is why I used nested CV, with feature selection and scaling inside each training fold.

### Ambroise and McLachlan 2002, PNAS 99:6562-6566, doi:10.1073/pnas.102102699

- **What they did / found:** showed that choosing genes using all samples before cross-validation gives over-optimistic error estimates. A later paper (Parker et al.) describes this as the selection bias that arises when gene selection is not repeated for each resampled training set.
- **What it means for my design:** the SelectKBest step sits inside the pipeline, so it is refitted on every training fold.

### Wood, Visscher and Mengersen 2007, Bioinformatics 23:1363-1370, doi:10.1093/bioinformatics/btm117

- **What they did / found:** examined bias in reported error rates (optimisation and selection bias), and showed that label permutations can detect bias and two-level (nested) cross-validation avoids it.
- **What it means for my design:** supports nested CV. A label-permutation check on my pipeline would be a good extra sanity test (not done yet).

### Parker, Gunter and Bedo 2007, BMC Bioinformatics 8:326, doi:10.1186/1471-2105-8-326

- **What they did / found:** analysed stratification bias in sample-reuse validation on small microarray datasets. Pooling test samples across folds before computing AUC can give large bias. Averaging per-fold AUCs avoids it, and stratified repeated holdout or balanced stratified CV is recommended.
- **What it means for my design:** I used stratified folds and scored AUC per fold, which matches their recommendation. I should read their methods to see exactly which setting the bias applies to before citing it.

### Nadeau and Bengio 2003, Machine Learning 52:239-281

- **What they did / found:** showed that naive variance estimates from overlapping resampled train/test splits are too small and proposed a corrected resampled t-test.
- **What it means for my design:** my 15 outer folds and my 100 subsamples overlap, so the reported standard deviations are not confidence intervals. I did not apply the corrected test.

---

## 4. Feature stability and interpretability

### Kalousis, Prados and Hilario 2007, Knowl Inf Syst 12:95-116, doi:10.1007/s10115-006-0040-8

- **What they did:** measured how sensitive feature-selection algorithms are to changes in the training set, using several stability measures on high-dimensional datasets.
- **What they found:** stability differs between algorithms, and different training samples can give different feature sets that still predict equally well, especially when features are redundant.
- **What it means for my design:** unstable top-gene lists are expected here (thousands of correlated genes, 101 samples). This is the frame for my stability analysis.

### Meinshausen and Buhlmann 2010, JRSS-B 72:417-473

- **What they did:** proposed stability selection, which repeats selection on subsamples and keeps features chosen with high frequency, with a bound on false selections.
- **What it means for my design:** my subsampling analysis is similar in spirit but has no selection threshold and no error control. Possible extension.

### Kuncheva 2007, "A stability index for feature selection"

- **What they did / found:** a stability index that corrects for overlap expected by chance between  feature subsets of equal size.
- **What it means for my design:** Jaccard does not correct for chance. My own back-of-envelope chance level for two random top-20 lists from 500 candidates is about 0.02 (to verify).

### Lundberg and Lee 2017, NeurIPS 30

- **What they did:** introduced SHAP, which unifies several feature-attribution methods under Shapley values from game theory.
- **What it means for my design:** background for the SHAP method. I used TreeExplainer on a random forest, which comes from a later paper (Lundberg et al. 2020, Nature Machine Intelligence, to verify details). SHAP on a standardised linear model would mostly repeat its coefficients, so I used a forest.

---

## 5. Biological and clinical context

### Ali et al. 2016, PLoS Medicine 13(12):e1002194, doi:10.1371/journal.pmed.1002194

- **What they did:** estimated the proportions of 22 immune cell types from expression data for almost 11,000 breast tumours and related them to subtype and outcome.
- **What it means for my design:** supports the idea that bulk expression carries immune signal, and that some top genes may reflect immune infiltration instead of tumour cells. This stays a hypothesis.

### Hammond et al. 2010, J Clin Oncol 28:2784-2795, doi:10.1200/JCO.2009.25.6529

- ASCO/CAP guideline for ER and PR testing by IHC (positive if at least 1% of tumour nuclei stain).
- For my design: context only. GSE42568 labels come from EIA with a different cut-off, so the two are not interchangeable.

### Perou et al. 2000, Nature 406:747-752; Sorlie et al. 2001, PNAS 98:10869-10874

- Introduced the intrinsic molecular subtypes of breast cancer. Use for the introduction: ER status is tied to luminal versus basal-like biology.