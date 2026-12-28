import pandas as pd

pheno = pd.read_pickle("data/GSE42568_pheno.pkl")
tissue = pheno["characteristics_ch1.0.tissue"]
er = pheno["characteristics_ch1.2.er_status"]

print(tissue.value_counts())
print()
print(er.value_counts(dropna=False))
print()
print(pd.crosstab(tissue, er))
