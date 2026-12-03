# -*- coding: utf-8 -*-
"""
15_pxd043715_curated.py — mouse proteome concordance with CURATED orthologue table
(reviewer minor comment 2)

Changes vs scripts/22_pxd043715_concordance.py:
  1. Standard exclusion instead of relying on the sentinel ratio:
     proteins with |log2 old/young| >= 10 (the original study's 100x
     sentinel imputations) are excluded; NO imputation is performed.
  2. Mouse -> human mapping via the MGI 'Human/Mouse/Rat Orthology
     with Homologous Phenotype' table (HMD_HumanPhenotype.rpt,
     downloaded from informatics.jax.org), restricted to unambiguous
     1:1 symbol pairs; symbol-capitalisation matching is dropped.
Outputs:
  rev2/pxd043715_curated_mapping.csv
  rev2/pxd043715_curated_concordance.csv
  figures/pxd043715_protein_concordance.png  (regenerated, orthologue-based)
"""
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = r"D:/workbuddy/outputs/2026-10-25-20-23-31/data/tms"
REF  = r"D:/workbuddy/outputs/2026-10-25-20-23-31/data/refs/MGI_HMD_HumanPhenotype.rpt"
OUT  = r"D:/workbuddy/outputs/2026-10-25-20-23-31/results/GSE268953"
REV  = OUT + r"/rev2"

## --- 1. curated orthologue table (MGI HMD) ---
hmd = pd.read_csv(REF, sep="\t", header=None,
                  names=["human", "human_entrez", "mouse", "mgi_id", "phenotype", "note"],
                  usecols=["human", "mouse"], dtype=str).dropna()
hmd = hmd[(hmd.human != "") & (hmd.mouse != "")]
n_raw = len(hmd)
cnt = hmd.groupby("mouse")["human"].nunique()
amb = cnt[cnt > 1].index            # mouse symbol maps to >1 human symbol
hmd1to1 = hmd[~hmd.mouse.isin(amb)].drop_duplicates(subset=["mouse"])
print(f"MGI HMD pairs: {n_raw} | ambiguous mouse symbols removed: {len(amb)} "
      f"| 1:1 mouse->human pairs kept: {len(hmd1to1)}")

## --- 2. mouse proteome (PXD043715), standard exclusion ---
v = list(pd.read_excel(f"{ROOT}/pride_4type.xlsx", sheet_name=None).values())[0]
v["GN"] = v["Description"].str.extract(r"GN=([^ ]+)")
m = v[["GN", "Abundance Ratio: (Old) / (Young)"]].dropna(subset=["GN"]).rename(columns={"GN": "mouse"})
n_all = len(m)
m["log2FC_protein_old_vs_young"] = np.log2(m["Abundance Ratio: (Old) / (Young)"].astype(float))
n_finite = np.isfinite(m["log2FC_protein_old_vs_young"]).sum()
sentinel = m["log2FC_protein_old_vs_young"].abs() >= 10
m = m[np.isfinite(m["log2FC_protein_old_vs_young"]) & ~sentinel].drop_duplicates(subset=["mouse"])
print(f"proteins with GN: {n_all} | not quantified in both groups (excluded): {n_all - n_finite} "
      f"| sentinel-imputed excluded (|log2FC|>=10): {int(sentinel.sum())} "
      f"| kept (unique mouse genes): {len(m)}")

## --- 3. curated mapping ---
m = m.merge(hmd1to1, on="mouse", how="left")
m["mapping"] = np.where(m.human.notna(), "MGI_1to1", "unmapped")
print("mapped to human orthologue:", m.human.notna().sum())
m.to_csv(f"{REV}/pxd043715_curated_mapping.csv", index=False)

## --- 4. human modules ---
fap = pd.read_csv(f"{OUT}/deg/DEG_FAP.csv"); myo = pd.read_csv(f"{OUT}/deg/DEG_Myonuclei.csv")
def gcol(df):
    for c in df.columns:
        if c.lower() in ("gene", "gene_id", "x", "row"): return c
    return df.columns[0]
fap_lfc = dict(zip(fap[gcol(fap)].astype(str), fap["log2FoldChange"]))
myo_lfc = dict(zip(myo[gcol(myo)].astype(str), myo["log2FoldChange"]))
m["fap_lfc"] = m["human"].map(fap_lfc)
m["myo_lfc"] = m["human"].map(myo_lfc)
m.to_csv(f"{REV}/pxd043715_curated_concordance.csv", index=False)

rows = []
for lab, hcol in [("FAP", "fap_lfc"), ("Myonuclei", "myo_lfc")]:
    s = m[m[hcol].notna()]
    if len(s) >= 5:
        rho, p = stats.spearmanr(s[hcol], s["log2FC_protein_old_vs_young"])
        agree = (np.sign(s[hcol]) == np.sign(s["log2FC_protein_old_vs_young"])).mean()
        rows.append(dict(module=lab, n=len(s), spearman_rho=rho, p=p, sign_agreement=agree))
        print(f"{lab}: n={len(s)} rho={rho:.2f} p={p:.3f} sign-agreement={agree:.0%}")
pd.DataFrame(rows).to_csv(f"{REV}/pxd043715_curated_stats.csv", index=False)

## --- 5. figure (same layout as original) ---
def smart_labels(ax, xs, ys, texts, fontsize=6.5):
    fig_ = ax.figure; fig_.canvas.draw(); rend = fig_.canvas.get_renderer()
    x0, x1 = ax.get_xlim(); placed = []
    cands = [(4,3,"left","bottom"),(4,-3,"left","top"),(-4,3,"right","bottom"),(-4,-3,"right","top"),
             (0,7,"center","bottom"),(0,-8,"center","top"),(10,0,"left","center"),(-10,0,"right","center"),
             (7,9,"left","bottom"),(-7,9,"right","bottom"),(7,-10,"left","top"),(-7,-10,"right","top")]
    for x, y, t in zip(xs, ys, texts):
        order = list(cands)
        if x > x0 + 0.75*(x1-x0): order.sort(key=lambda c: c[2] != "right")
        chosen = None
        for dx, dy, ha, va in order:
            a = ax.annotate(t,(x,y),fontsize=fontsize,xytext=(dx,dy),textcoords="offset points",
                            ha=ha,va=va,zorder=5)
            bb = a.get_window_extent(renderer=rend)
            if not any(bb.overlaps(pb) for pb in placed): chosen = a; break
            a.remove()
        if chosen is None:
            for k in range(1,9):
                a = ax.annotate(t,(x,y),fontsize=fontsize,xytext=(0,7+k*9),textcoords="offset points",
                                ha="center",va="bottom",zorder=5)
                bb = a.get_window_extent(renderer=rend)
                if not any(bb.overlaps(pb) for pb in placed): chosen = a; break
                a.remove()
        if chosen is None:
            chosen = ax.annotate(t,(x,y),fontsize=fontsize,xytext=(4,3),textcoords="offset points",zorder=5)
        placed.append(chosen.get_window_extent(renderer=rend))

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
for ax, hcol, col, title in [(axes[0], "fap_lfc", "#C0392B", "FAP-module proteins"),
                             (axes[1], "myo_lfc", "#2E86C1", "Myonuclei-module proteins")]:
    s = m[m[hcol].notna()]
    ax.scatter(s[hcol], s["log2FC_protein_old_vs_young"], c=col, s=40, alpha=0.8)
    smart_labels(ax, s[hcol].values, s["log2FC_protein_old_vs_young"].values, s["mouse"].values)
    ax.axhline(0, color="grey", lw=0.8, ls="--"); ax.axvline(0, color="grey", lw=0.8, ls="--")
    ax.set_xlabel("human RNA log2FC (Aged vs Young)")
    ax.set_ylabel("mouse gastrocnemius protein log2FC (Old/Young)")
    ax.set_title(title + " (PXD043715, MGI orthologues)", fontsize=10, fontweight="bold")
fig.suptitle("Cross-species protein-level concordance (curated MGI 1:1 orthologues, "
             "sentinel-imputed proteins excluded)", fontweight="bold", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(f"{OUT}/figures/pxd043715_protein_concordance.png", dpi=220, bbox_inches="tight")
print("figure saved")
