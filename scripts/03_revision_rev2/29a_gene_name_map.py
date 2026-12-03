# -*- coding: utf-8 -*-
"""
R1 comment 1 & 2: gene nomenclature table (Table S21) + KEGG/Reactome ORA (Table S20).

29a: build symbol -> full gene name (+ Entrez) map via mygene for every gene
     appearing in the DEG results; save gene_name_map.csv for reuse.
"""
import os
import sys
import time
import pandas as pd

BASE = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953"
OUT = os.path.join(BASE, "rev2", "anno")
os.makedirs(OUT, exist_ok=True)

# ---- 1. collect all symbols from DEG results (the full tested universe) ----
deg = pd.read_csv(os.path.join(BASE, "deg", "DEG_all_celltypes.csv"))
symbols = sorted(deg["gene"].dropna().unique())
print("unique symbols in DEG universe:", len(symbols))

# also add genes named in tables/figures that may not be DEGs
extra = ["NR1D1", "NR1D2", "PER1", "PER3", "DBP", "HLF", "TEF", "CRY1", "CRY2",
         "ARNTL", "ARNTL2", "NPAS2", "CLOCK", "MUSK", "IL6", "IL6R", "PRG4",
         "ADAMTS16", "CCL2", "LUM", "COL1A1", "PDGFRA", "MMP2", "MMP14",
         "CXCL8", "TGFB1", "DCN", "FOSL1", "FOSL2", "FOS", "BATF", "MAFK",
         "CEBPA", "CEBPB", "CEBPD", "NFIA", "NFIX", "RUNX2", "TEAD1",
         "NR4A1", "NR4A2", "KLF4", "SP1", "MEF2C", "PPARG", "GAS7", "RGS5"]
symbols = sorted(set(symbols) | set(extra))
print("with curated extras:", len(symbols))

# ---- 2. batch query mygene ----
import mygene
mg = mygene.MyGeneInfo()
FIELDS = "name,symbol,alias,entrezgene,uniprot"
recs = []
B = 1000
for i in range(0, len(symbols), B):
    batch = symbols[i:i + B]
    res = mg.querymany(batch, scopes="symbol", fields=FIELDS,
                       species="human", returnall=True)
    for m in res["out"]:
        recs.append({"query": m.get("query"),
                     "name": m.get("name"),
                     "matched_symbol": m.get("symbol"),
                     "alias": "; ".join(m["alias"]) if isinstance(m.get("alias"), list) else m.get("alias"),
                     "entrez": m.get("entrezgene")})
    for q in res["missing"]:
        recs.append({"query": q, "name": None, "matched_symbol": None,
                     "alias": None, "entrez": None})
    print(f"batch {i // B + 1}: {len(batch)} queried")
    time.sleep(0.5)

mp = pd.DataFrame(recs)
mp = mp.drop_duplicates(subset="query", keep="first")
mp.to_csv(os.path.join(OUT, "gene_name_map.csv"), index=False)

n_ok = mp["name"].notna().sum()
print(f"mapped {n_ok}/{len(mp)} symbols with full names; "
      f"unmapped: {sorted(mp.loc[mp['name'].isna(), 'query'])[:20]}")

# entrez map for ORA
em = mp.dropna(subset=["entrez"])[["query", "entrez"]].copy()
em["entrez"] = em["entrez"].astype(int).astype(str)
em.to_csv(os.path.join(OUT, "symbol_to_entrez.csv"), index=False)
print("symbol_to_entrez saved:", len(em))
