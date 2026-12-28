import os, warnings
os.environ["PYTHONWARNINGS"] = "ignore"
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (balanced_accuracy_score, confusion_matrix,
                             roc_auc_score, roc_curve)
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

Xtr = pd.read_pickle("data/X_train_rank.pkl"); ytr = pd.read_pickle("data/y_train.pkl")
Xex = pd.read_pickle("data/X_ext_rank.pkl");   yex = pd.read_pickle("data/y_ext.pkl")
assert list(Xtr.columns) == list(Xex.columns), "probe order differs between datasets"

esr1 = [p.strip() for p in open("data/esr1_probes.txt").read().split("\n") if p.strip()]
ESR1_MAIN = "205225_at"
inner = StratifiedKFold(n_splits=3, shuffle=True, random_state=0)

def zscore(X):
    # per-gene z-score using this dataset's own (unlabelled) mean and SD
    return (X - X.mean()) / X.std().replace(0, 1)

def tuned(clf, grid):
    pipe = Pipeline([("scale", StandardScaler()),
                     ("select", SelectKBest(f_classif)),
                     ("clf", clf)])
    return GridSearchCV(pipe, grid, cv=inner, scoring="balanced_accuracy", n_jobs=-1)

def make_models():
    return {
        "LogReg": tuned(LogisticRegression(max_iter=5000, class_weight="balanced"),
                        {"select__k": [100, 500, 2000], "clf__C": [0.001, 0.01, 0.1, 1]}),
        "Linear SVM": tuned(SVC(kernel="linear", class_weight="balanced"),
                            {"select__k": [100, 500, 2000], "clf__C": [0.0001, 0.001, 0.01, 0.1]}),
        "Random forest": tuned(RandomForestClassifier(n_estimators=300,
                               class_weight="balanced_subsample", random_state=0, n_jobs=1),
                               {"select__k": [100, 500, 2000], "clf__min_samples_leaf": [1, 3]}),
    }

def scores_and_preds(clf, Z):
    s = clf.decision_function(Z) if hasattr(clf, "decision_function") else clf.predict_proba(Z)[:, 1]
    return s, clf.predict(Z)

def bootstrap_ci(y, s, pred, n=1000, seed=0):
    rng = np.random.default_rng(seed)
    y = np.asarray(y); ba, auc = [], []
    for _ in range(n):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) < 2:
            continue
        ba.append(balanced_accuracy_score(y[i], pred[i])); auc.append(roc_auc_score(y[i], s[i]))
    return np.percentile(ba, [2.5, 97.5]), np.percentile(auc, [2.5, 97.5])

rows, roc_data = [], {}

def evaluate(label, y, s, pred, feature_set):
    cm = confusion_matrix(y, pred, labels=[0, 1])      # rows = true 0/1, cols = predicted 0/1
    tn, fp, fn, tp = cm.ravel()
    ba, auc = balanced_accuracy_score(y, pred), roc_auc_score(y, s)
    (ba_lo, ba_hi), (au_lo, au_hi) = bootstrap_ci(y, s, pred)
    print(f"\n[{feature_set}] {label}")
    print(f"  balanced accuracy {ba:.3f} (95% bootstrap CI {ba_lo:.3f}-{ba_hi:.3f})")
    print(f"  ROC-AUC           {auc:.3f} (95% bootstrap CI {au_lo:.3f}-{au_hi:.3f})")
    print(f"  sensitivity (ER+) {tp/(tp+fn):.3f} | specificity (ER-) {tn/(tn+fp):.3f}")
    print(f"  confusion matrix [[TN FP],[FN TP]] = {cm.tolist()}")
    rows.append({"feature_set": feature_set, "model": label, "balanced_accuracy": ba,
                 "ba_ci_low": ba_lo, "ba_ci_high": ba_hi, "roc_auc": auc,
                 "auc_ci_low": au_lo, "auc_ci_high": au_hi,
                 "TN": tn, "FP": fp, "FN": fn, "TP": tp})
    if feature_set == "Full features":
        roc_data[label] = roc_curve(y, s)[:2]

for feature_set, drop in [("Full features", []), ("ESR1 probes removed", esr1)]:
    Xt, Xe = Xtr.drop(columns=drop), Xex.drop(columns=drop)
    Ze = zscore(Xe)
    print(f"\n===== {feature_set}: train {Xt.shape}, external {Xe.shape} =====")
    for name, gs in make_models().items():
        gs.fit(Xt, ytr)                                   # tuning uses training data only
        best = gs.best_estimator_
        print(f"{name}: chosen {gs.best_params_}")
        Zsel = best.named_steps["select"].transform(Ze.values)   # skip the training scaler on purpose
        s, pred = scores_and_preds(best.named_steps["clf"], Zsel)
        evaluate(name, yex, s, pred, feature_set)

# single-probe baseline
Zt = zscore(Xtr)
base = LogisticRegression(class_weight="balanced").fit(Zt[[ESR1_MAIN]], ytr)
Zb = zscore(Xex)[[ESR1_MAIN]]
evaluate("ESR1 probe only", yex, base.decision_function(Zb), base.predict(Zb), "Full features")

pd.DataFrame(rows).round(4).to_csv("results/external_test_results.csv", index=False)

plt.figure(figsize=(5.5, 5))
for label, (fpr, tpr) in roc_data.items():
    plt.plot(fpr, tpr, label=label)
plt.plot([0, 1], [0, 1], "k--", lw=0.8)
plt.xlabel("False positive rate"); plt.ylabel("True positive rate")
plt.title("External test (GSE7390, n=198)")
plt.legend(fontsize=8); plt.tight_layout()
plt.savefig("figures/external_roc.png", dpi=150)
print("\nSaved results/external_test_results.csv and figures/external_roc.png")