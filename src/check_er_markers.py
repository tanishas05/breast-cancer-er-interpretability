import numpy as np
import pandas as pd
import GEOparse
from sklearn.metrics import roc_auc_score

Xtr = pd.read_pickle("data/X_train_rank.pkl"); ytr = pd.read_pickle("data/y_train.pkl")
Xex = pd.read_pickle("data/X_ext_rank.pkl");   yex = pd.read_pickle("data/y_ext.pkl")

gse = GEOparse.get_GEO(filepath="data/GSE42568_family.soft.gz", silent=True)
ann = list(gse.gpls.values())[0].table.set_index("ID")["Gene Symbol"].astype(str)

genes = ["ESR1", "GATA3", "XBP1", "TFF1", "FOXA1", "PGR", "MLPH", "ERBB2"]
rows = []
for g in genes:
    probes = [p for p in ann.index[ann.str.contains(rf"(?:^|\s///\s){g}(?:\s///\s|$)", regex=True)]
              if p in Xtr.columns and p in Xex.columns]
    for p in probes:
        rows.append({"gene": g, "probe": p,
                     "AUC_train(GSE42568)": round(roc_auc_score(ytr, Xtr[p]), 3),
                     "AUC_external(GSE7390)": round(roc_auc_score(yex, Xex[p]), 3)})
out = pd.DataFrame(rows).sort_values(["gene", "AUC_train(GSE42568)"], ascending=[True, False])
print(out.to_string(index=False))
out.to_csv("results/er_marker_aucs.csv", index=False)