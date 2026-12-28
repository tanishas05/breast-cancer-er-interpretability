import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

R42 = pd.read_pickle("data/X_train_rank.pkl")
R73 = pd.read_pickle("data/X_ext_rank.pkl")
y42 = pd.read_pickle("data/y_train.pkl")
y73 = pd.read_pickle("data/y_ext.pkl")

def zscore_genes(X):
    # each gene standardised using this dataset's own samples; no labels used
    return (X - X.mean(axis=0)) / X.std(axis=0).replace(0, 1)

Z42, Z73 = zscore_genes(R42), zscore_genes(R73)

both = pd.concat([Z42, Z73])
p = PCA(n_components=2, random_state=0).fit(both)
P = p.transform(both)
a, b = P[:len(Z42)], P[len(Z42):]
v = p.explained_variance_ratio_

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
ax[0].scatter(a[:, 0], a[:, 1], s=14, label="GSE42568 (train)")
ax[0].scatter(b[:, 0], b[:, 1], s=14, label="GSE7390 (external)")
ax[0].set_title(f"Rank + per-dataset gene z-score, by dataset\n(PC1 {v[0]:.0%}, PC2 {v[1]:.0%})")
ax[0].legend()

for z, y, mk, nm in [(a, y42, "o", "train"), (b, y73, "^", "external")]:
    for lab, col in [(1, "tab:red"), (0, "tab:blue")]:
        m = (y.values == lab)
        ax[1].scatter(z[m, 0], z[m, 1], s=16, c=col, marker=mk,
                      label=f"{nm} ER{'+' if lab else '-'}")
ax[1].set_title("Same plot, by ER status")
ax[1].legend(fontsize=7)

for x in ax:
    x.set_xlabel("PC1"); x.set_ylabel("PC2")
plt.tight_layout()
plt.savefig("figures/pca_batch_check.png", dpi=150)
print("Saved figures/pca_batch_check.png")