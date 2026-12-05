# ============================================================
# rev2 #34 (Reviewer 2 Major-3 addendum): TSS-proximal peak
# coverage fraction from the deposited peak-count matrices.
#
#   For each sample: sum of counts of peaks overlapping any
#   TSS +/- 2 kb window, divided by total peak counts.
#   NOTE: this is a descriptive peak-level distribution metric,
#   NOT the ENCODE TSS enrichment score (which needs fragments).
#   Inputs: deposited 10x Multiome features.tsv.gz + matrix.mtx.gz
#           (GSE268953), UCSC refGene (data/annotation/refGene_chr*.json)
# ============================================================
import gzip, json, glob, os
import numpy as np
from bisect import bisect_left
from scipy.io import mmread

PROJ = "D:/workbuddy/outputs/2026-10-25-20-23-31"
DATA = os.path.join(PROJ, "data/GSE268953")
OUT = os.path.join(PROJ, "results/GSE268953/rev2/anno/tss_proximal_peak_fraction.csv")
FLANK = 2000

# ---- 1) TSS positions per chromosome (dedup, sorted) ----
tss = {}
for f in glob.glob(os.path.join(PROJ, "data/annotation/refGene_chr*.json")):
    d = json.load(open(f))
    for r in d["refGene"]:
        t = r["txStart"] if r["strand"] == "+" else r["txEnd"]
        tss.setdefault(r["chrom"], set()).add(t)
tss = {c: np.array(sorted(s)) for c, s in tss.items() if c in
       {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}}
n_tss = sum(len(v) for v in tss.values())
print(f"TSS positions: {n_tss} unique, {len(tss)} chromosomes")

def peak_is_prox(chrom, s, e):
    """Peak [s,e] overlaps some TSS +/- FLANK window."""
    arr = tss.get(chrom)
    if arr is None:
        return False
    lo = s - FLANK
    hi = e + FLANK
    i = bisect_left(arr, lo)
    return i < len(arr) and arr[i] <= hi

# ---- 2) per-sample computation ----
samples = sorted(glob.glob(os.path.join(DATA, "GSE268953_*_features.tsv.gz")))
rows = []
for ffeat in samples:
    name = os.path.basename(ffeat).replace("_features.tsv.gz", "")
    fmat = os.path.join(DATA, name + "_matrix.mtx.gz")
    peak_rows, peak_coords = [], []
    with gzip.open(ffeat, "rt") as fh:
        for i, line in enumerate(fh):          # line i == matrix row i (1-based +1)
            p = line.rstrip("\n").split("\t")
            if p[2] == "Peaks":
                peak_rows.append(i + 1)         # mtx rows are 1-based
                peak_coords.append((p[3], int(p[4]), int(p[5])))
    prox = np.array([peak_is_prox(*c) for c in peak_coords])
    M = mmread(fmat).tocsr()                     # rows = all features (GE + Peaks)
    s = np.asarray(M.sum(axis=1)).ravel().astype(np.float64)   # per-feature counts
    pr = np.array(peak_rows) - 1                 # to 0-based dense index
    counts = s[pr]
    tot = counts.sum()
    tss_counts = counts[prox].sum()
    frac = tss_counts / tot
    rows.append((name, len(peak_rows), int(prox.sum()), int(M.shape[1]),
                 int(tot), int(tss_counts), frac))
    print(f"{name}: peaks={len(peak_rows)} prox={prox.sum()} cells={M.shape[1]} "
          f"frac={frac:.4f}", flush=True)

import pandas as pd
df = pd.DataFrame(rows, columns=["sample", "n_peaks", "n_peaks_tss_prox",
                                 "n_barcodes", "total_peak_counts",
                                 "tss_prox_peak_counts",
                                 "tss_proximal_count_fraction"])
df["group"] = df["sample"].str.extract(r"(Young|Aged)_")
df.to_csv(OUT, index=False)
print("\nsaved ->", OUT)
print(df[["sample", "group", "tss_proximal_count_fraction"]].to_string())
print("\nsummary by group:")
print(df.groupby("group")["tss_proximal_count_fraction"].describe().round(4))
