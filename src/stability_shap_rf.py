import warnings
warnings.filterwarnings("ignore")

import itertools
import numpy as np
import pandas as pd
import shap
import GEOparse
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.model_selection import StratifiedShuffleSplit

X = pd.read_pickle("data/X_train_rank.pkl")
y = pd.read_pickle("data/y_train.pkl")
esr1 = [p.strip() for p in open("data/esr1_probes.txt").read().split("\n") if p.strip()]

gse = GEOparse.get_GEO(filepath="data/GSE42568_family.soft.gz", silent=True)
sym = list(gse.gpls.values())[0].table.set_index("ID")["Gene Symbol"]

TOP, N, K = 20, 100, 500                      # fixed in advance
sss = StratifiedShuffleSplit(n_splits=N, train_size=0.8, random_state=0)   # same subsamples as before

def class1(sv):
    if isinstance(sv, list):
        return np.asarray(sv[1])
    sv = np.asarray(sv)
    return sv[:, :, 1] if sv.ndim == 3 else sv

def top_sets(Xd):
    sets = []
    for tr, te in sss.split(Xd, y):
        Xt, yt = Xd.iloc[tr], y.iloc[tr]
        idx = SelectKBest(f_classif, k=K).fit(Xt, yt).get_support(indices=True)   # training subsample only
        rf = RandomForestClassifier(n_estimators=300, min_samples_leaf=3,
                                    class_weight="balanced_subsample",
                                    random_state=0, n_jobs=-1).fit(Xt.values[:, idx], yt)
        sv = class1(shap.TreeExplainer(rf).shap_values(Xd.values[te][:, idx]))
        imp = np.abs(sv).mean(axis=0)
        sets.append(set(Xd.columns[idx[np.argsort(-imp)[:TOP]]]))
    return sets

def jaccard_mean(sets):
    return np.mean([len(a & b) / len(a | b) for a, b in itertools.combinations(sets, 2)])

for label, Xd in [("Full features", X), ("ESR1 probes removed", X.drop(columns=esr1))]:
    sets = top_sets(Xd)
    freq = pd.Series([p for s in sets for p in s]).value_counts() / N
    table = pd.DataFrame({"probe": freq.index, "gene": sym.reindex(freq.index).values,
                          "freq": freq.values}).head(25)
    print(f"\n=== SHAP (random forest): {label} ===")
    print(f"Mean pairwise Jaccard of top-{TOP}: {jaccard_mean(sets):.3f}")
    print(f"Probes ever in a top-{TOP} list: {len(freq)}")
    print(f"Probes in top-{TOP} in >=50% of runs: {(freq >= 0.5).sum()}")
    print(table.to_string(index=False))
    tag = "full" if label.startswith("Full") else "ablated"
    table.to_csv(f"results/stability_shap_rf_{tag}.csv", index=False)