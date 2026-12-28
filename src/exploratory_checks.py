import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import GEOparse
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

Xtr = pd.read_pickle("data/X_train_rank.pkl"); ytr = pd.read_pickle("data/y_train.pkl")
Xex = pd.read_pickle("data/X_ext_rank.pkl");   yex = pd.read_pickle("data/y_ext.pkl")
esr1 = [p.strip() for p in open("data/esr1_probes.txt").read().split("\n") if p.strip()]
MAIN = "205225_at"

gse = GEOparse.get_GEO(filepath="data/GSE42568_family.soft.gz", silent=True)
sym = list(gse.gpls.values())[0].table.set_index("ID")["Gene Symbol"]

def zscore(X):
    return (X - X.mean()) / X.std().replace(0, 1)

Ze = zscore(Xex)
scaler = StandardScaler().fit(Xtr)
Ztr = scaler.transform(Xtr)

# ---- Part A: F-statistic ranks of ESR1 probes in the training set ----
F, _ = f_classif(Ztr, ytr)
F = np.nan_to_num(F)
rank = pd.Series(F, index=Xtr.columns).rank(ascending=False).astype(int)
print("F-statistic rank of each ESR1 probe among 22,277 (1 = strongest):")
for p in esr1:
    print(f"  {p:14s} rank {rank[p]:6d}   in top 500: {rank[p] <= 500}   in top 100: {rank[p] <= 100}")
print("\nTop 10 probes by training F-statistic:")
top10 = rank.sort_values().head(10).index
for p in top10:
    print(f"  {p:14s} {str(sym.get(p)):20s} rank {rank[p]}")

# ---- Part B: predictions of the three models (settings chosen in the external test) ----
specs = {
    "LogReg":        (500, LogisticRegression(C=0.001, max_iter=5000, class_weight="balanced")),
    "Linear SVM":    (500, SVC(kernel="linear", C=0.001, class_weight="balanced")),
    "Random forest": (100, RandomForestClassifier(n_estimators=300, min_samples_leaf=3,
                           class_weight="balanced_subsample", random_state=0, n_jobs=-1)),
}
preds, scores = {}, {}
for name, (k, clf) in specs.items():
    sel = SelectKBest(f_classif, k=k).fit(Ztr, ytr)
    clf.fit(sel.transform(Ztr), ytr)
    Zs = sel.transform(Ze.values)
    scores[name] = clf.decision_function(Zs) if hasattr(clf, "decision_function") else clf.predict_proba(Zs)[:, 1]
    preds[name] = clf.predict(Zs)

base = LogisticRegression(class_weight="balanced").fit(zscore(Xtr)[[MAIN]], ytr)
Zb = Ze[[MAIN]]
b_score, b_pred = base.decision_function(Zb), base.predict(Zb)

# ---- Part C: paired bootstrap (baseline minus model) on identical resamples ----
y = np.asarray(yex)
rng = np.random.default_rng(0)
B = 2000
draws = [rng.integers(0, len(y), len(y)) for _ in range(B)]
draws = [i for i in draws if len(set(y[i])) == 2]

rows = []
for name in specs:
    d_ba, d_auc = [], []
    for i in draws:
        d_ba.append(balanced_accuracy_score(y[i], b_pred[i]) - balanced_accuracy_score(y[i], preds[name][i]))
        d_auc.append(roc_auc_score(y[i], b_score[i]) - roc_auc_score(y[i], scores[name][i]))
    for metric, d in [("balanced_accuracy", d_ba), ("roc_auc", d_auc)]:
        lo, hi = np.percentile(d, [2.5, 97.5])
        rows.append({"model": name, "metric": metric, "mean_diff_baseline_minus_model": round(np.mean(d), 3),
                     "ci_low": round(lo, 3), "ci_high": round(hi, 3),
                     "share_of_resamples_baseline_better": round(np.mean(np.array(d) > 0), 3)})
out = pd.DataFrame(rows)
print("\nPaired bootstrap, ESR1 baseline minus full model (external set, 2000 resamples):")
print(out.to_string(index=False))
out.to_csv("results/exploratory_paired_bootstrap.csv", index=False)