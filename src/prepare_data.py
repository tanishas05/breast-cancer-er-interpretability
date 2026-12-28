import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

e42 = pd.read_pickle("data/GSE42568_expr.pkl")
p42 = pd.read_pickle("data/GSE42568_pheno.pkl")
e73 = pd.read_pickle("data/GSE7390_expr.pkl")
p73 = pd.read_pickle("data/GSE7390_pheno.pkl")

shared = e42.index.intersection(e73.index)

# --- training set: labelled tumours only
er42 = pd.to_numeric(p42["characteristics_ch1.2.er_status"], errors="coerce")
keep = (p42["characteristics_ch1.0.tissue"] == "breast cancer") & er42.notna()
ids42 = keep[keep].index
X42 = e42.loc[shared, ids42].T            # samples x probes
y42 = er42[ids42].astype(int)

# --- external set
er73 = pd.to_numeric(p73["characteristics_ch1.12.er"], errors="coerce").dropna()
X73 = e73.loc[shared, er73.index].T
y73 = er73.astype(int)

print("Train:", X42.shape, "ER+ =", int(y42.sum()), "ER- =", int((y42 == 0).sum()))
print("External:", X73.shape, "ER+ =", int(y73.sum()), "ER- =", int((y73 == 0).sum()))

# --- within-sample rank normalisation (each sample uses only its own values)
def rank_norm(X):
    return X.rank(axis=1, pct=True)

R42, R73 = rank_norm(X42), rank_norm(X73)

# --- save aligned data for the modelling step
X42.to_pickle("data/X_train_raw.pkl");   R42.to_pickle("data/X_train_rank.pkl")
X73.to_pickle("data/X_ext_raw.pkl");     R73.to_pickle("data/X_ext_rank.pkl")
y42.to_pickle("data/y_train.pkl");       y73.to_pickle("data/y_ext.pkl")

# --- exploratory PCA (visualisation only, not used for modelling)
def pca2(A, B):
    both = pd.concat([A, B])
    p = PCA(n_components=2, random_state=0).fit(both)
    Z = p.transform(both)
    return Z[:len(A)], Z[len(A):], p.explained_variance_ratio_

fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))

za, zb, v = pca2(X42, X73)
ax[0].scatter(za[:, 0], za[:, 1], s=14, label="GSE42568 (train)")
ax[0].scatter(zb[:, 0], zb[:, 1], s=14, label="GSE7390 (external)")
ax[0].set_title(f"Raw values, by dataset (PC1 {v[0]:.0%}, PC2 {v[1]:.0%})")
ax[0].legend()

za, zb, v = pca2(R42, R73)
ax[1].scatter(za[:, 0], za[:, 1], s=14, label="GSE42568 (train)")
ax[1].scatter(zb[:, 0], zb[:, 1], s=14, label="GSE7390 (external)")
ax[1].set_title(f"Rank-normalised, by dataset (PC1 {v[0]:.0%}, PC2 {v[1]:.0%})")
ax[1].legend()

for z, y, mk, nm in [(za, y42, "o", "train"), (zb, y73, "^", "external")]:
    for lab, col in [(1, "tab:red"), (0, "tab:blue")]:
        m = (y.values == lab)
        ax[2].scatter(z[m, 0], z[m, 1], s=16, c=col, marker=mk,
                      label=f"{nm} ER{'+' if lab else '-'}")
ax[2].set_title("Rank-normalised, by ER status")
ax[2].legend(fontsize=7)

for a in ax:
    a.set_xlabel("PC1"); a.set_ylabel("PC2")
plt.tight_layout()
plt.savefig("figures/pca_normalisation_check.png", dpi=150)
print("Saved figures/pca_normalisation_check.png")