import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, confusion_matrix
from sklearn.mixture import GaussianMixture

PROBE = "205225_at"

expr42 = pd.read_pickle("data/GSE42568_expr.pkl")
pheno42 = pd.read_pickle("data/GSE42568_pheno.pkl")
expr20 = pd.read_pickle("data/GSE2034_expr.pkl")

# keep tumours with a real ER label
er = pheno42["characteristics_ch1.2.er_status"]
keep = (pheno42["characteristics_ch1.0.tissue"] == "breast cancer") & er.isin(["0", "1"])
y = er[keep].astype(int)
x = expr42.loc[PROBE, keep.index[keep]]

# 1) How well does ESR1 alone separate the labels?
print("ESR1 alone, ROC-AUC:", round(roc_auc_score(y, x), 3))

# 2) Unsupervised 2-component mixture (no labels used), then compare with truth
gmm = GaussianMixture(n_components=2, random_state=0).fit(x.values.reshape(-1, 1))
high = np.argmax(gmm.means_.ravel())
pred = (gmm.predict(x.values.reshape(-1, 1)) == high).astype(int)
print("Mixture means:", gmm.means_.ravel().round(2))
print("Balanced accuracy vs clinical ER:", round(balanced_accuracy_score(y, pred), 3))
print("Confusion matrix (rows = true 0/1, cols = predicted 0/1):")
print(confusion_matrix(y, pred))

# 3) Apply the same unsupervised method to GSE2034 (log2 first)
x20 = np.log2(expr20.loc[PROBE].clip(lower=1))
gmm20 = GaussianMixture(n_components=2, random_state=0).fit(x20.values.reshape(-1, 1))
high20 = np.argmax(gmm20.means_.ravel())
lab20 = (gmm20.predict(x20.values.reshape(-1, 1)) == high20).astype(int)
print("\nGSE2034 mixture means (log2):", gmm20.means_.ravel().round(2))
print("GSE2034 inferred ER+ fraction:", round(lab20.mean(), 2),
      "| GSE42568 true ER+ fraction:", round(y.mean(), 2))