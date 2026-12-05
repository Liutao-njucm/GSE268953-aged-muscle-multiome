# -*- coding: utf-8 -*-
"""
Figure S9 (v3, journal-style two-panel dot matrix):
Unbiased pathway over-representation (Table S20b).
Panel A = Down-regulated DEGs, Panel B = Up-regulated DEGs.
Columns = the 5 cell types (no down/up interleaving on the x axis).
Rows within each panel are grouped by database: a blank spacer row with a
bold "KEGG pathways" / "Reactome pathways" section header separates the two
blocks, so KEGG and Reactome hits are never mixed. Marker shape encoding is
dropped (redundant once rows are grouped).
Dot size = overlapping DEGs; colour = -log10(BH padj). 600 dpi PNG.
Data: rev2/anno/pathway_ORA_results.csv (identical to Table S20b, 73 rows).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = r"D:\workbuddy\outputs\2026-10-25-20-23-31\results\GSE268953"
OUT1 = r"C:\Users\wang\Desktop\投稿文章\Genes投稿\Figure S9.png"
OUT2 = os.path.join(BASE, "submission", "Supplementary_Figures", "FigureS9.png")

df = pd.read_csv(os.path.join(BASE, "rev2", "anno", "pathway_ORA_results.csv"))
sig = df[df["padj"] < 0.05].copy()
assert len(sig) == 73, len(sig)

CELLS = ["EC", "FAP", "MuSC", "Myonuclei", "SMC/Pericyte"]

# ------------------------------------------------- select top-8 per group
sel = []
for ct in CELLS:
    for d in ("down", "up"):
        sel.append(sig[(sig["celltype"] == ct)
                       & (sig["direction"] == d)].nsmallest(8, "padj"))
sel = pd.concat(sel, ignore_index=True)


# ------------------------------------------------- build rows for one panel
def build_rows(direction):
    """Return (items, block_ranges, headers, n_rows).

    items        : list of (database, celltype, pathway_name) or None (spacer)
    block_ranges : list of (start, end_inclusive) row indices per database
    headers      : list of (y, text) database section headers
    Layout: blank spacer row, "KEGG pathways" header row, KEGG block, blank
    spacer with the heavy block separator just above it, "Reactome pathways"
    header row, Reactome block. Both headers sit inside the frame.
    """
    sub = sel[sel["direction"] == direction]
    blocks, seen = [], set()
    for db in ("KEGG", "Reactome"):
        blk = []
        for ct in CELLS:
            part = sub[(sub["database"] == db) & (sub["celltype"] == ct)]
            for name in part.sort_values("padj")["pathway_name"]:
                if name not in seen:
                    seen.add(name)
                    blk.append((db, ct, name))
        blocks.append(blk)
    kegg, react = blocks
    items = [None] + kegg + [None] + react
    n = len(items)
    k = len(kegg)
    block_ranges = []
    if kegg:
        block_ranges.append((1, k))
    if react:
        block_ranges.append((k + 2, n - 1))
    headers = []
    if kegg:
        headers.append((0, "KEGG pathways"))
    if react:
        headers.append((k + 1, "Reactome pathways"))
    return items, block_ranges, headers, n


panels = {d: build_rows(d) for d in ("down", "up")}
nA = panels["down"][3]
nB = panels["up"][3]

vmin = float((-np.log10(sel["padj"])).min())
vmax = float((-np.log10(sel["padj"])).max())


def s_of(n):
    return 30 + 42 * (n - 1)          # overlap 1..12 -> 30..482


# ------------------------------------------------- figure & axes
figH = 3.4 + 0.295 * (nA + nB) + 1.4          # titles + x labels + legends
fig = plt.figure(figsize=(11.5, figH))
gs = fig.add_gridspec(nrows=2, ncols=1, height_ratios=[nA, nB],
                      left=0.295, right=0.865, top=0.925, bottom=0.085,
                      hspace=0.14)
axA = fig.add_subplot(gs[0])
axB = fig.add_subplot(gs[1], sharex=axA)

PANEL_TITLES = {"down": ("A", "Down-regulated DEGs"),
                "up": ("B", "Up-regulated DEGs")}

for direction, ax in (("down", axA), ("up", axB)):
    items, block_ranges, headers, n_rows = panels[direction]

    # light separators between cell-type sub-blocks inside each database block
    for s0, s1 in block_ranges:
        prev_ct = items[s0][1]
        for i in range(s0 + 1, s1 + 1):
            ct = items[i][1]
            if ct != prev_ct:
                ax.axhline(i - 0.5, color="0.90", lw=0.7, zorder=0)
            prev_ct = ct
    # heavier line between the KEGG and Reactome blocks (above the spacer
    # row that carries the "Reactome pathways" header)
    if len(block_ranges) == 2:
        ax.axhline(block_ranges[1][0] - 1.5, color="0.35", lw=1.1, zorder=1)
    # light vertical lines between cell-type columns
    for j in range(1, len(CELLS) - 1):
        ax.axvline(j - 0.5, color="0.90", lw=0.7, zorder=0)

    # dots (y = row index within items, i.e. counting spacer rows)
    sub = sel[sel["direction"] == direction]
    pw_row = {it[2]: i for i, it in enumerate(items) if it is not None}
    assert len(pw_row) == sum(1 for it in items if it is not None)
    for _, r in sub.iterrows():
        ax.scatter(CELLS.index(r["celltype"]), pw_row[r["pathway_name"]],
                   s=s_of(r["overlap"]),
                   c=[-np.log10(r["padj"])], cmap="viridis",
                   vmin=vmin, vmax=vmax, marker="o",
                   edgecolors="black", linewidths=0.55, zorder=3)

    ax.set_xlim(-0.5, len(CELLS) - 0.5)
    ax.set_ylim(n_rows - 0.5, -0.5)
    ax.set_yticks(range(n_rows))
    labels = [("" if it is None else
               (it[2] if len(it[2]) <= 50 else it[2][:49].rstrip() + "…"))
              for it in items]
    ax.set_yticklabels(labels, fontsize=8.6)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks(range(len(CELLS)))
    ax.tick_params(axis="x", length=0, pad=6)
    for sp in ("top", "right", "left", "bottom"):
        ax.spines[sp].set_color("0.4")

    # database section headers in the label gutter
    for y, txt in headers:
        ax.text(-0.012, y, txt, transform=ax.get_yaxis_transform(),
                ha="right", va="center", fontsize=9.5, fontweight="bold",
                color="0.15", clip_on=False)

    # panel title
    tag, title = PANEL_TITLES[direction]
    ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=26)
    ax.text(-0.012, 1.055, tag, transform=ax.transAxes, fontsize=14,
            fontweight="bold", ha="right", va="bottom")

axB.set_xticklabels(CELLS, fontsize=9.5)
axA.tick_params(labelbottom=False)

# -------------------------------- colourbar (right) + size legend below
cax = fig.add_axes([0.895, 0.62, 0.015, 0.24])
sm = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(vmin, vmax))
cbar = fig.colorbar(sm, cax=cax)
cbar.set_label("-log10(BH padj)", fontsize=9.5)
cbar.ax.tick_params(labelsize=8.5)

handles = [
    Line2D([], [], marker="o", ls="", color="0.62", markeredgecolor="black",
           markersize=np.sqrt(s_of(n)) / 1.12, label=str(n))
    for n in (1, 4, 8, 13)
]
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.872, 0.60),
           ncol=4, fontsize=9, frameon=False, handletextpad=0.5,
           columnspacing=1.5, title="Overlap DEGs", title_fontsize=9)

fig.suptitle("Unbiased pathway over-representation of age-associated DEGs "
             "(significant hits, Table S20b)", fontsize=13.5, y=0.975, x=0.55)

fig.savefig(OUT1, dpi=600, bbox_inches="tight")
os.makedirs(os.path.dirname(OUT2), exist_ok=True)
fig.savefig(OUT2, dpi=600, bbox_inches="tight")
print("panel A rows:", nA, "| panel B rows:", nB, "| dots:", len(sel))
print("saved:", OUT1)
print("saved:", OUT2)
