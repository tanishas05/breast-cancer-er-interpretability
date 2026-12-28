import numpy as np
import pandas as pd
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.dummy import DummyClassifier
from sklearn.model_selection import (RepeatedStratifiedKFold, StratifiedKFold,
                                     GridSearchCV, cross_validate)

X = pd.read_pickle("data/X_train_rank.pkl")   # 101 samples x 22,277 probes
y = pd.read_pickle("data/y_train.pkl")

# Scaling and feature selection live INSIDE the pipeline, so they are
# re-fitted on each training fold and never see the test fold.
pipe = Pipeline([
    ("scale", StandardScaler()),
    ("select", SelectKBest(f_classif)),
    ("clf", LogisticRegression(max_iter=5000, class_weight="balanced")),
])
grid = {"select__k": [100, 500, 2000], "clf__C": [0.001, 0.01, 0.1, 1]}

inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=0)   # tunes k and C
outer = RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=42)  # estimates performance

model = GridSearchCV(pipe, grid, cv=inner, scoring="balanced_accuracy", n_jobs=-1)

metrics = ["balanced_accuracy", "roc_auc"]
res = cross_validate(model, X, y, cv=outer, scoring=metrics)
base = cross_validate(DummyClassifier(strategy="most_frequent"), X, y,
                      cv=outer, scoring=metrics)

def show(name, r):
    for m in metrics:
        s = r[f"test_{m}"]
        print(f"{name:22s} {m:18s} {s.mean():.3f} ± {s.std():.3f}  "
              f"(min {s.min():.3f}, max {s.max():.3f})")

show("Dummy (majority)", base)
show("LogReg (nested CV)", res)

pd.DataFrame({m: res[f"test_{m}"] for m in metrics}).to_csv("data/cv_logreg_scores.csv")