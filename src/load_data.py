import os
import GEOparse

for name in ["GSE42568", "GSE7390"]:
    if os.path.exists(f"data/{name}_expr.pkl"):
        print(name, "already saved, skipping")
        continue
    gse = GEOparse.get_GEO(filepath=f"data/{name}_family.soft.gz")
    expr = gse.pivot_samples("VALUE")
    pheno = gse.phenotype_data

    print("=====", name)
    print("Expression shape (probes x samples):", expr.shape)
    print("Value range:", float(expr.min().min()), "to", float(expr.max().max()))
    print("Phenotype columns:")
    for col in pheno.columns:
        print("  ", col)
    print("First sample's characteristics:")
    print(pheno.iloc[0].filter(like="characteristics"))

    expr.to_pickle(f"data/{name}_expr.pkl")
    pheno.to_pickle(f"data/{name}_pheno.pkl")
    pheno.to_csv(f"data/{name}_pheno.csv")