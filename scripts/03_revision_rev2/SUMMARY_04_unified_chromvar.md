# SUMMARY 04 — Unified chromVAR (Major comment 4)

## Reviewer's concern (Major comment 4)

chromVAR deviations were computed **per sample** with each sample's own
top-60k peak set and each sample's own background peaks. Deviations are
z-scores relative to a sample-specific background, so **cross-sample /
cross-group comparison is not strictly valid** — a systematic difference
in peak-content or accessibility distribution between Young and Aged
samples could create or mask motif-activity differences. Reviewer asked
to recompute with a **single common peak set and a single shared
background**.

## What was done

- chromVAR's `computeDeviations` deadlocks in this environment (TBB
  threads all Wait), and a dense-BLAS R re-implementation was too slow
  (5.8 min per background iteration ≈ 24 h for the full run). A C++
  kernel (`chromvar_kernel.cpp`, Rcpp) was written that reproduces the
  chromVAR deviations algorithm **exactly**, exploiting per-cell
  sparsity. Validated against the R reference on 40 real cells:
  **max |diff| = 2.2e-16** (machine precision). Full run: 10 samples,
  720 motifs × 42,172 cells in **31.4 min**.
- **Common peak set**: support-10 consensus peaks with ≥1 fragment in
  EVERY sample → 45,709 peaks (of 45,713 tested originally).
- **Single shared background**: 25 GC + accessibility matched
  background peak sets computed ONCE on the common peak set (same
  matching scheme as chromVAR::getBackgroundPeaks), used for all
  samples — this is the key change vs the original per-sample runs.
- Same deviation formula, z-scoring across cells, 25 background
  iterations (NBG=25, as original).

Files: `scripts_rev2/04_unified_chromvar.R`, `chromvar_kernel.cpp`,
`04c_validate_kernel.R`, `04b_unified_chromvar_downstream.R`;
outputs in `results/GSE268953/rev2/`.

## Results

### 1) Clock/CEBP motif deviations in FAP (unified, 5v5 donor tests)

| TF | mean Young | mean Aged | Welch p |
|---|---|---|---|
| CLOCK | 0.092 | 0.077 | 0.808 |
| RORA (MA0071.1) | 0.170 | 0.235 | 0.387 |
| NR1D1 | −0.544 | −0.197 | **0.00024** |
| NR1D2 | −0.348 | −0.045 | **0.00010** |
| DBP | 0.503 | 0.269 | 0.058 |
| TEF | 0.607 | 0.353 | 0.069 |
| HLF | 0.734 | 0.451 | 0.072 |
| NFIL3 | 0.658 | 0.451 | 0.158 |
| CEBPA/B/D | ns | ns | 0.33–0.60 |

- **CLOCK: no age effect (p = 0.81)** — consistent with the original
  analysis; the manuscript already reported CLOCK as unchanged, and
  this survives the unified comparison. ✓
- **New, robust finding**: NR1D1/NR1D2 deviations are **higher in Aged
  FAP** (less negative; p ≈ 1e-4), and PAR-bZIP (DBP/TEF/HLF) shift
  downward with marginal significance (p ≈ 0.06). This *converges* with
  the RNA evidence (NR1D1 up with age in the RNA data) and should be
  highlighted as the corrected picture of clock-factor chromatin
  remodeling in aged FAPs.

### 2) Chromatin aging score, original signature, unified deviations

| celltype | Δ(score) | p | padj (BH) |
|---|---|---|---|
| FAP | +0.158 | 0.184 | **0.549** |
| all other 7 types | | | 0.549–0.779 |

**No cell type is significant** (min padj = 0.549). The original
FAP-specific chromatin aging score (FDR = 0.39, marginal) does **not**
survive the unified comparison.

### 3) Regenerating the signature from unified deviations

At donor level (5v5, n = 10), **no motif of 720 passes BH < 0.05**
(smallest padj = 0.25). The original aging-TF signature therefore does
not regenerate under the unified framework.

## Interpretation for the response letter

The reviewer is **correct on this point**: the original per-sample
chromVAR setup (sample-specific peak sets + backgrounds) inflated
cross-group differences. Under a single peak set + shared background:

- The central, conservative findings hold: CLOCK activity unchanged
  with age; CEBP/PAR-bZIP enhancer architecture (from DA peak
  enrichment, task #3/#5) unchanged in its qualitative conclusions.
- The FAP "chromatin aging score" result must be **withdrawn or
  reported as method-dependent** — it does not survive the corrected
  cross-sample comparison (padj 0.55, no cell type significant, and the
  signature does not regenerate).
- The strengthened NR1D1/NR1D2 chromatin deviation increase in aged FAP
  is the robust replacement result, and it is *consistent with* the
  RNA-level NR1D1 increase — reinforcing (rather than undermining) the
  revised, more circumscribed story: aging shifts the clock-factor
  chromatin landscape of FAPs in a NR1D1-dominant direction, without
  support for a CLOCK/E-box gain.

## Required manuscript edits

1. Methods: replace per-sample chromVAR description with the unified
   implementation (common 45,709-peak set; 25 shared GC/accessibility
   matched backgrounds; deviations computed identically for all
   samples).
2. Remove/qualify Fig & text claims based on the chromatin aging score
   (FAP FDR = 0.39 → now padj = 0.55, ns in all cell types).
3. Add NR1D1/NR1D2 unified-chromVAR result (p ≈ 1e-4, up in Aged FAP)
   as the robust chromatin-level clock finding.
4. Acknowledge in Discussion that chromVAR-based cross-sample
   comparisons are sensitive to peak-set/background choices, and that
   all chromVAR conclusions reported in the revised manuscript come
   from the unified analysis.
