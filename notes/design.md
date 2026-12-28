Training set: GSE42568, 101 tumours (67 ER+, 34 ER−). Normals and the 3 unlabelled tumours are excluded.
External test set: GSE7390, 198 tumours, used only once at the end, with no tuning on it.
Features: the 22,277 shared probes. Choosing probes by ID uses no expression values, so it isn't leakage.
Normalisation: convert each sample's values to within-sample ranks. This uses only that sample's own values, so nothing leaks between train and test, and it removes the scale difference.
Metrics: balanced accuracy and ROC-AUC, with repeated stratified CV.
Ablation: with and without all ESR1 probes, found by gene symbol in the platform annotation.