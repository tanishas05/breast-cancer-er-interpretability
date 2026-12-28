import pandas as pd
import matplotlib.pyplot as plt

files = {"LogReg coef": "results/stability_logreg_full.csv",
         "F-test": "results/stability_univariate_full.csv",
         "SHAP (RF)": "results/stability_shap_rf_full.csv"}

per_method = {}
for name, f in files.items():
    d = pd.read_csv(f).dropna(subset=["gene"])
    per_method[name] = d.groupby("gene")["freq"].max()   # collapse probes to genes

tab = pd.DataFrame(per_method)
tab["n_methods"] = tab.notna().sum(axis=1)
tab["mean_freq"] = tab[list(files)].mean(axis=1)
shared = tab[tab["n_methods"] >= 2].sort_values(["n_methods", "mean_freq"], ascending=False)
print("Genes in the saved top-25 list of at least two methods")
print("(blank = outside that method's saved top 25, NOT zero):\n")
print(shared.round(2).to_string())
shared.round(3).to_csv("results/stability_consensus_genes.csv")

# Jaccard bar chart (values copied from the three stability runs)
jac = pd.DataFrame({"LogReg coef": [0.102, 0.101],
                    "F-test": [0.253, 0.253],
                    "SHAP (RF)": [0.143, 0.134]},
                   index=["Full features", "ESR1 removed"])
ax = jac.T.plot.bar(figsize=(6, 4), rot=0)
ax.set_ylabel("Mean pairwise Jaccard (top-20)")
ax.set_title("Feature-list stability across 100 subsamples")
plt.tight_layout()
plt.savefig("figures/stability_comparison.png", dpi=150)
print("\nSaved figures/stability_comparison.png")