# -*- coding: utf-8 -*-
"""
R1 comment 2: unbiased pathway over-representation (KEGG + Reactome) of the
DEG up/down sets per cell type. Universe = all genes tested in that cell type.
Output: rev2/anno/pathway_ORA_results.csv + Table_S20 xlsx (built later).
"""
import os
import pandas as pd
import numpy as np
from scipy.stats import hypergeom


def bh(pvals):
    """Benjamini-Hochberg FDR (same as R p.adjust(method='BH'))."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out

BASE = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953"
ANNO = os.path.join(BASE, "rev2", "anno")

# ---------------- gene universe per cell type ----------------
deg = pd.read_csv(os.path.join(BASE, "deg", "DEG_all_celltypes.csv"))
deg = deg.dropna(subset=["gene"]).copy()
deg["sig"] = (deg["padj"] < 0.05) & (deg["log2FoldChange"].abs() > 1)

# ---------------- KEGG gene sets (entrez -> symbol) ----------------
s2e = pd.read_csv(os.path.join(ANNO, "symbol_to_entrez.csv"), dtype=str)
e2s = dict(zip(s2e["entrez"], s2e["query"]))

kegg = {}
for line in open(os.path.join(ANNO, "kegg_link.tsv"), encoding="utf-8"):
    pw, gene = line.rstrip("\n").split("\t")
    entrez = gene.split(":")[1]
    sym = e2s.get(entrez)
    if sym:
        kegg.setdefault(pw, set()).add(sym)
kegg_names = {}
for line in open(os.path.join(ANNO, "kegg_list.tsv"), encoding="utf-8"):
    pw, name = line.rstrip("\n").split("\t")
    kegg_names["path:" + pw] = name.replace(" - Homo sapiens (human)", "")

# ---------------- Reactome gene sets (symbols in GMT) ----------------
react = {}
for line in open(os.path.join(ANNO, "ReactomePathways.gmt"), encoding="latin-1"):
    line = line.strip()
    if not line or "\t" not in line:
        continue
    parts = line.split("\t")
    if len(parts) < 3:
        continue
    name, rid, genes = parts[0], parts[1], parts[2:]
    if rid.startswith("R-HSA"):
        react[rid] = set(genes)
react_names = pd.read_csv(os.path.join(ANNO, "ReactomePathways.txt"), sep="\t", header=None,
                          names=["rid", "name", "species"])
react_names = dict(zip(react_names[react_names["species"] == "Homo sapiens"]["rid"],
                       react_names[react_names["species"] == "Homo sapiens"]["name"]))

print("KEGG sets:", len(kegg), "| Reactome human sets:", len(react))


def ora(sig_set, universe, gene_sets, min_set=5, max_set=800):
    sig_set = set(sig_set) & universe
    rows = []
    for pw, genes in gene_sets.items():
        g = genes & universe
        k = len(g)
        if k < min_set or k > max_set:
            continue
        x = len(g & sig_set)
        if x == 0:
            continue
        p = hypergeom.sf(x - 1, len(universe), k, len(sig_set))
        rows.append({"pathway_id": pw, "genes_in_set": k,
                     "overlap": x, "fold": round(x / (len(sig_set) * k / len(universe) + 1e-12), 2),
                     "p": p,
                     "genes": ";".join(sorted(g & sig_set))})
    d = pd.DataFrame(rows)
    if len(d):
        d["padj"] = bh(d["p"].values)
        d = d.sort_values("padj")
    return d


results = []
for ct, sub in deg.groupby("celltype"):
    universe = set(sub["gene"])
    for direction, lab in [(True, "up"), (False, "down")]:
        up_mask = sub["log2FoldChange"] > 0
        mask = sub["sig"] & (up_mask if direction else ~up_mask)
        sig = set(sub.loc[mask, "gene"])
        if len(sig) < 3:
            continue
        for db, sets, names in [("KEGG", kegg, kegg_names), ("Reactome", react, react_names)]:
            d = ora(sig, universe, sets)
            if len(d):
                d["celltype"] = ct
                d["direction"] = lab
                d["n_sig"] = len(sig)
                d["database"] = db
                d["pathway_name"] = d["pathway_id"].map(names)
                results.append(d)
    print(ct, "done")

allres = pd.concat(results, ignore_index=True)
allres = allres.sort_values(["celltype", "direction", "database", "padj"])
allres.to_csv(os.path.join(ANNO, "pathway_ORA_results.csv"), index=False)
print("total rows:", len(allres), "| padj<0.05:", (allres["padj"] < 0.05).sum())
print(allres[(allres["padj"] < 0.05)].groupby(["database", "direction"]).size())
