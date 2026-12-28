import os, warnings
os.environ["PYTHONWARNINGS"] = "ignore"
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import (GridSearchCV, RepeatedStratifiedKFold,
                                     StratifiedKFold, cross_validate)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

X = pd.read_pickle("data/X_train_rank.pkl")
y = pd.read_pickle("data/y_train.pkl")

# Remove every ESR1 probe. This is chosen by gene identity, not by looking at data.
esr1 = [p.strip() for p in open("data/esr1_probes.txt").read().split("\n") if p.strip()]
present = [p for p in esr1 if p in X.columns]
print("ESR1 probes removed:", present)
X_abl = X.drop(columns=present)
print("Features before/after:", X.shape[1], "/", X_abl.shape[1])

outer = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=42)  # same splits as before
inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=0)

def tuned(clf, grid):
    pipe = Pipeline([("scale", StandardScaler()),
                     ("select", SelectKBest(f_classif)),
                     ("clf", clf)])
    return GridSearchCV(pipe, grid, cv=inner, scoring="balanced_accuracy", n_jobs=-1)

models = {
    "LogReg": tuned(LogisticRegression(max_iter=5000, class_weight="balanced"),
                    {"select__k": [100, 500, 2000], "clf__C": [0.001, 0.01, 0.1, 1]}),
    "Linear SVM": tuned(SVC(kernel="linear", class_weight="balanced"),
                        {"select__k": [100, 500, 2000], "clf__C": [0.0001, 0.001, 0.01, 0.1]}),
    "Random forest": tuned(RandomForestClassifier(n_estimators=300, class_weight="balanced_subsample",
                                                  random_state=0, n_jobs=1),
                           {"select__k": [100, 500, 2000], "clf__min_samples_leaf": [1, 3]}),
}

metrics = ["balanced_accuracy", "roc_auc"]
rows = {}
for name, m in models.items():
    print("Running:", name, flush=True)
    r = cross_validate(m, X_abl, y, cv=outer, scoring=metrics)
    rows[name] = {k: r[f"test_{k}"] for k in metrics}
    for k in metrics:
        s = rows[name][k]
        print(f"  {k:18s} {s.mean():.3f} ± {s.std():.3f}  (min {s.min():.3f}, max {s.max():.3f})")

long = pd.DataFrame([{"model": n, "fold": i, "metric": k, "score": v}
                     for n, d in rows.items() for k, arr in d.items() for i, v in enumerate(arr)])
long.to_csv("results/cv_ablation_scores_by_fold.csv", index=False)

# paired comparison with the full-feature run on identical folds
full = pd.read_csv("results/cv_scores_by_fold.csv")
print("\nAblated minus full (same folds):")
for n in models:
    for k in metrics:
        a = long[(long.model == n) & (long.metric == k)].sort_values("fold")["score"].values
        f = full[(full.model == n) & (full.metric == k)].sort_values("fold")["score"].values
        d = a - f
        print(f"  {n:14s} {k:18s} full {f.mean():.3f} -> ablated {a.mean():.3f}  "
              f"(diff {d.mean():+.3f}; ablated better in {(d > 0).sum()}/{len(d)} folds)")