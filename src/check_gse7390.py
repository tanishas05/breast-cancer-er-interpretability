import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

e42 = pd.read_pickle("data/GSE42568_expr.pkl")
p42 = pd.read_pickle("data/GSE42568_pheno.pkl")
e73 = pd.read_pickle("data/GSE7390_expr.pkl")
p73 = pd.read_pickle("data/GSE7390_pheno.pkl")

# --- ER labels in the external set
er73 = pd.to_numeric(p73["characteristics_ch1.12.er"], errors="coerce")
print("GSE7390 ER values:")
print(p73["characteristics_ch1.12.er"].value_counts(dropna=False))

# --- context: lymph node status in the training set
print("\nGSE42568 lymph node status (tumours):")
tum42 = p42["characteristics_ch1.0.tissue"] == "breast cancer"
print(p42.loc[tum42, "characteristics_ch1.5.lymph node status"].value_counts(dropna=False))

# --- shared probes
shared = e42.index.intersection(e73.index)
print("\nShared probes:", len(shared), "| GSE42568:", e42.shape[0], "| GSE7390:", e73.shape[0])

# --- scale comparison on shared probes only
for name, e in [("GSE42568", e42.loc[shared]), ("GSE7390", e73.loc[shared])]:
    v = e.values.ravel()
    print(f"{name}: median={np.median(v):.2f}  5th pct={np.percentile(v,5):.2f}  "
          f"95th pct={np.percentile(v,95):.2f}  min={v.min():.2f}  max={v.max():.2f}")

# --- does ESR1 (205225_at) separate the true labels in each set?
PROBE = "205225_at"
er42 = pd.to_numeric(p42["characteristics_ch1.2.er_status"], errors="coerce")
m42 = tum42 & er42.notna()
m73 = er73.notna()
print("\nESR1 ROC-AUC vs clinical ER:")
print("  GSE42568:", round(roc_auc_score(er42[m42], e42.loc[PROBE, m42[m42].index]), 3))
print("  GSE7390 :", round(roc_auc_score(er73[m73], e73.loc[PROBE, m73[m73].index]), 3))