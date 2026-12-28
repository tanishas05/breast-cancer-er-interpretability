Training set: GSE42568, 101 tumours (67 ER+, 34 ER−). Normals and the 3 unlabelled tumours are excluded.
External test set: GSE7390, 198 tumours, used only once at the end, with no tuning on it.
Features: the 22,277 shared probes. Choosing probes by ID uses no expression values, so it isn't leakage.
Normalisation: convert each sample's values to within-sample ranks. This uses only that sample's own values, so nothing leaks between train and test, and it removes the scale difference.
Metrics: balanced accuracy and ROC-AUC, with repeated stratified CV.
Ablation: with and without all ESR1 probes, found by gene symbol in the platform annotation.



Cross-validated scores were similar with and without ESR1 (ablation).
Top-20 lists from logistic regression coefficients were unstable (Jaccard 0.10), and F-test rankings were more stable but still modest (0.25).
Textbook ER genes were absent from the top lists, which is why we ran the marker check.

External per-gene AUCs of 8 predefined marker genes were inspected as a diagnostic; no model or hyperparameter was changed in response.



The three models and their hyperparameters will be chosen by inner CV on the full training set only.
Each external sample is rank-normalised, and genes are then z-scored using the external set's own mean and standard deviation (this uses its unlabelled values, so it's transductive).
The external test runs once, reporting balanced accuracy, ROC-AUC and the confusion matrix. Whatever we see will be reported, even if it's much lower than the CV numbers.
Your prediction, in a sentence or two: will external performance be higher or lower than the training CV, and why? The marker AUCs suggested the external labels may be cleaner, but that is only a hint.