import warnings
warnings.filterwarnings("ignore")

import itertools
import numpy as np
import pandas as pd
import GEOparse
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedShuffleSplit
from sklearn.preprocessing import StandardScaler

X = pd.read_pickle("data/X_train_rank.pkl")
y = pd.read_pickle("data/y_train.pkl")
esr1 = [p.strip() for p in open("data/esr1_probes.txt").read().split("\n") if p.strip()]

# probe -> gene symbol
gse = GEOparse.get_GEO(filepath="data/GSE42568_family.soft.gz", silent=True)
sym = list(gse.gpls.values())[0].table.set_index("ID")["Gene Symbol"]

TOP, N, K, C = 20, 100, 500, 0.01      # fixed in advance, not tuned
sss = StratifiedShuffleSplit(n_splits=N, train_size=0.8, random_state=0)

def top_sets(Xd):
    sets = []
    for tr, _ in sss.split(Xd, y):
        Xt, yt = Xd.iloc[tr], y.iloc[tr]
        Z = StandardScaler().fit_transform(Xt)          # fitted on this subsample only
        idx = SelectKBest(f_classif, k=K).fit(Z, yt).get_support(indices=True)
        clf = LogisticRegression(C=C, max_iter=5000, class_weight="balanced").fit(Z[:, idx], yt)
        order = np.argsort(-np.abs(clf.coef_[0]))[:TOP]
        sets.append(set(Xd.columns[idx[order]]))
    return sets

def jaccard_mean(sets):
    return np.mean([len(a & b) / len(a | b) for a, b in itertools.combinations(sets, 2)])

for label, Xd in [("Full features", X), ("ESR1 probes removed", X.drop(columns=esr1))]:
    sets = top_sets(Xd)
    freq = pd.Series([p for s in sets for p in s]).value_counts() / N
    table = pd.DataFrame({"probe": freq.index, "gene": sym.reindex(freq.index).values,
                          "freq": freq.values}).head(25)
    print(f"\n=== {label} ===")
    print(f"Mean pairwise Jaccard of top-{TOP} lists: {jaccard_mean(sets):.3f}")
    print(f"Probes ever in a top-{TOP} list: {len(freq)}")
    print(f"Probes in top-{TOP} in >=50% of runs: {(freq >= 0.5).sum()}")
    print(table.to_string(index=False))
    tag = "full" if label.startswith("Full") else "ablated"
    table.to_csv(f"results/stability_logreg_{tag}.csv", index=False)