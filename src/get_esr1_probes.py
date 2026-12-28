import GEOparse

gse = GEOparse.get_GEO(filepath="data/GSE42568_family.soft.gz", silent=True)
gpl = list(gse.gpls.values())[0]
tbl = gpl.table
print("Annotation columns:", list(tbl.columns))

sym_col = [c for c in tbl.columns if "symbol" in c.lower()][0]
mask = tbl[sym_col].astype(str).str.contains(r"(?:^|\s///\s)ESR1(?:\s///\s|$)", regex=True)
probes = tbl.loc[mask, "ID"].tolist()
print("ESR1 probes on the platform:", probes)

with open("data/esr1_probes.txt", "w") as f:
    f.write("\n".join(probes))