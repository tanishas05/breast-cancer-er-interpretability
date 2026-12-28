import os, warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import shap
import GEOparse
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif

os.makedirs("figures", exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

Xtr = pd.read_pickle("data/X_train_rank.pkl"); ytr = pd.read_pickle("data/y_train.pkl")
Xex = pd.read_pickle("data/X_ext_rank.pkl");   yex = pd.read_pickle("data/y_ext.pkl")
MAIN = "205225_at"

gse = GEOparse.get_GEO(filepath="data/GSE42568_family.soft.gz", silent=True)
sym = list(gse.gpls.values())[0].table.set_index("ID")["Gene Symbol"]

def label(p):
    g = sym.get(p, None)
    if not isinstance(g, str) or g in ("nan", "", "---"):
        return p
    return f"{g.split(' /// ')[0]} ({p})"

def z(s):
    return (s - s.mean()) / s.std()

# ---------- Figure 1 ----------
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4))
cnt = pd.DataFrame({"GSE42568\n(train)": ytr.value_counts(),
                    "GSE7390\n(external)": yex.value_counts()}).T[[1, 0]]
cnt.columns = ["ER+", "ER-"]
cnt.plot.bar(ax=ax[0], rot=0, color=["tab:red", "tab:blue"])
for c in ax[0].containers:
    ax[0].bar_label(c)
ax[0].set_ylabel("Tumours"); ax[0].set_title("A. Class balance")

groups = [("train\nER-", z(Xtr[MAIN])[(ytr == 0).values], "tab:blue"),
          ("train\nER+", z(Xtr[MAIN])[(ytr == 1).values], "tab:red"),
          ("external\nER-", z(Xex[MAIN])[(yex == 0).values], "tab:blue"),
          ("external\nER+", z(Xex[MAIN])[(yex == 1).values], "tab:red")]
rng = np.random.default_rng(0)
for i, (lab, vals, col) in enumerate(groups):
    pos = i + (0.4 if i >= 2 else 0)
    ax[1].boxplot(vals, positions=[pos], widths=0.5, showfliers=False)
    ax[1].scatter(pos + rng.uniform(-0.15, 0.15, len(vals)), vals, s=8, alpha=0.6, color=col)
ax[1].set_xticks([0, 1, 2.4, 3.4]); ax[1].set_xticklabels([g[0] for g in groups])
ax[1].set_ylabel("ESR1 (205225_at)\nrank-normalised, then z-scored", fontsize=9)
ax[1].set_title("B. ESR1 expression by clinical ER status")
plt.tight_layout(); plt.savefig("figures/fig1_data_overview.png", dpi=150); plt.close()
print("Figure 1 done", flush=True)

# ---------- Figure 2 ----------
cv = pd.read_csv("results/cv_scores_by_fold.csv")
ext = pd.read_csv("results/external_test_results.csv")
ext = ext[ext.feature_set == "Full features"].set_index("model")
order_cv = ["Dummy (majority)", "ESR1 probe only", "LogReg", "Linear SVM", "Random forest"]
order_ext = ["ESR1 probe only", "LogReg", "Linear SVM", "Random forest"]
w = 0.38

fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3), sharey=True)
for j, (m, lab) in enumerate([("balanced_accuracy", "Balanced accuracy"), ("roc_auc", "ROC-AUC")]):
    g = cv[cv.metric == m].groupby("model")["score"].agg(["mean", "std"]).reindex(order_cv)
    ax[0].bar(np.arange(len(order_cv)) + (j - 0.5) * w, g["mean"], w, yerr=g["std"], capsize=3, label=lab)
ax[0].set_xticks(range(len(order_cv))); ax[0].set_xticklabels(order_cv, rotation=20, ha="right")
ax[0].set_title("A. Cross-validation on GSE42568\n(mean ± SD over 15 outer folds)")
ax[0].set_ylabel("Score"); ax[0].set_ylim(0, 1.05)
ax[0].axhline(0.5, ls=":", c="gray"); ax[0].legend(loc="lower right")

for j, (col, lo, hi, lab) in enumerate([("balanced_accuracy", "ba_ci_low", "ba_ci_high", "Balanced accuracy"),
                                        ("roc_auc", "auc_ci_low", "auc_ci_high", "ROC-AUC")]):
    e = ext.loc[order_ext]
    ax[1].bar(np.arange(len(order_ext)) + (j - 0.5) * w, e[col], w,
              yerr=[e[col] - e[lo], e[hi] - e[col]], capsize=3, label=lab)
ax[1].set_xticks(range(len(order_ext))); ax[1].set_xticklabels(order_ext, rotation=20, ha="right")
ax[1].set_title("B. External test on GSE7390 (run once)\n(point estimate, 95% bootstrap CI)")
ax[1].axhline(0.5, ls=":", c="gray"); ax[1].legend(loc="lower right")
plt.tight_layout(); plt.savefig("figures/fig2_model_comparison.png", dpi=150); plt.close()
print("Figure 2 done", flush=True)

# ---------- Figure 3: SHAP summary (random forest on all 101 training samples) ----------
K = 100
sel = SelectKBest(f_classif, k=K).fit(Xtr, ytr)
idx = sel.get_support(indices=True)
Xs = Xtr.iloc[:, idx]
rf = RandomForestClassifier(n_estimators=300, min_samples_leaf=3, class_weight="balanced_subsample",
                            random_state=0, n_jobs=-1).fit(Xs.values, ytr)
sv = shap.TreeExplainer(rf).shap_values(Xs.values)
if isinstance(sv, list):
    sv = np.asarray(sv[1])
else:
    sv = np.asarray(sv)
    if sv.ndim == 3:
        sv = sv[:, :, 1]
plt.figure()
shap.summary_plot(sv, Xs.values, feature_names=[label(p) for p in Xs.columns],
                  max_display=15, show=False)
plt.title("SHAP values for ER+ (random forest, in-sample, top 15 of 100 probes)", fontsize=9)
plt.savefig("figures/fig3_shap_summary_rf.png", dpi=150, bbox_inches="tight"); plt.close()
print("Figure 3 done", flush=True)

# ---------- Figure 4: selection frequency across 100 subsamples ----------
files = {"LogReg coefficients": "results/stability_logreg_full.csv",
         "Univariate F-test": "results/stability_univariate_full.csv",
         "SHAP (random forest)": "results/stability_shap_rf_full.csv"}
jac = {"LogReg coefficients": 0.102, "Univariate F-test": 0.253, "SHAP (random forest)": 0.143}
fig, ax = plt.subplots(1, 3, figsize=(14, 4.8), sharex=True)
for a, (name, f) in zip(ax, files.items()):
    d = pd.read_csv(f).head(12)
    a.barh([label(p) for p in d["probe"]][::-1], d["freq"][::-1], color="tab:gray")
    a.set_title(f"{name}\nmean Jaccard = {jac[name]:.2f}", fontsize=10)
    a.set_xlabel("Share of 100 subsamples with probe in top 20"); a.set_xlim(0, 1)
plt.tight_layout(); plt.savefig("figures/fig4_selection_frequency.png", dpi=150); plt.close()
print("Figure 4 done", flush=True)
print("Saved:", [f for f in sorted(os.listdir("figures")) if f.startswith("fig")])
