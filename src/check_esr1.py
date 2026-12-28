import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

PROBE = "205225_at"  # main ESR1 probe; the script checks it exists

expr42 = pd.read_pickle("data/GSE42568_expr.pkl")
pheno42 = pd.read_pickle("data/GSE42568_pheno.pkl")
expr20 = pd.read_pickle("data/GSE2034_expr.pkl")

for name, e in [("GSE42568", expr42), ("GSE2034", expr20)]:
    print(name, "has", PROBE, ":", PROBE in e.index)

# --- GSE2034 is on a raw scale, so log2-transform a copy for plotting
esr1_20 = np.log2(expr20.loc[PROBE].clip(lower=1))

# --- GSE42568: ESR1 level vs the real ER label (tumours only)
esr1_42 = expr42.loc[PROBE]
er = pheno42["characteristics_ch1.2.er_status"]
tumour = pheno42["characteristics_ch1.0.tissue"].str.lower() != "normal breast"
df = pd.DataFrame({"esr1": esr1_42, "er": er})[tumour]

print("\nER label values in tumours:", df["er"].unique())
print(df.groupby("er")["esr1"].describe())

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for label, g in df.groupby("er"):
    ax[0].hist(g["esr1"], bins=20, alpha=0.6, label=str(label))
ax[0].set_title("GSE42568: ESR1 by clinical ER status")
ax[0].set_xlabel("ESR1 (log2)")
ax[0].legend()

ax[1].hist(esr1_20, bins=30)
ax[1].set_title("GSE2034: ESR1 distribution (log2)")
ax[1].set_xlabel("ESR1 (log2)")

plt.tight_layout()
plt.savefig("figures/esr1_check.png", dpi=150)
print("\nSaved figures/esr1_check.png")