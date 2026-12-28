import os, warnings
os.environ["PYTHONWARNINGS"] = "ignore"      # silences warnings in worker processes too
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.dummy import DummyClassifier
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
ESR1 = "205225_at"

outer = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=42)  # same splits for every model
inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=0)

def tuned(clf, grid):
    pipe = Pipeline([("scale", StandardScaler()),
                     ("select", SelectKBest(f_classif)),
                     ("clf", clf)])
    return GridSearchCV(pipe, grid, cv=inner, scoring="balanced_accuracy", n_jobs=-1)

models = {
    "Dummy (majority)": DummyClassifier(strategy="most_frequent"),
    "ESR1 probe only": Pipeline([
        ("pick", ColumnTransformer([("g", "passthrough", [ESR1])])),
        ("clf", LogisticRegression(class_weight="balanced")),
    ]),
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
    r = cross_validate(m, X, y, cv=outer, scoring=metrics)
    rows[name] = {k: r[f"test_{k}"] for k in metrics}
    for k in metrics:
        s = rows[name][k]
        print(f"  {k:18s} {s.mean():.3f} ± {s.std():.3f}  (min {s.min():.3f}, max {s.max():.3f})")

os.makedirs("results", exist_ok=True)
long = pd.DataFrame([{"model": n, "fold": i, "metric": k, "score": v}
                     for n, d in rows.items() for k, arr in d.items() for i, v in enumerate(arr)])
long.to_csv("results/cv_scores_by_fold.csv", index=False)
summary = long.groupby(["model", "metric"])["score"].agg(["mean", "std", "min", "max"]).round(3)
summary.to_csv("results/cv_summary.csv")
print("\n", summary)

# paired differences vs ESR1-only (same folds), descriptive only
for k in metrics:
    base = rows["ESR1 probe only"][k]
    for n in ["LogReg", "Linear SVM", "Random forest"]:
        d = rows[n][k] - base
        print(f"{k}: {n} minus ESR1-only = {d.mean():+.3f} (folds where better: {(d > 0).sum()}/{len(d)})")