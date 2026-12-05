# Analysis code — Circadian repressor collapse primes the aged muscle niche

Analysis code for the manuscript of the same title; citation details will be added once the
article is published.

The study integrates single-nucleus ATAC and RNA sequencing of human hamstring muscle
from five young and five aged male donors (GSE268953) to ask which regulatory elements
change with age inside each cell type, which transcription factors rewrite them, and how
much of that chromatin remodelling reaches the transcriptome.

**This repository contains code only.** Raw data are public (see `docs/DATA_SOURCES.md`);
processed result tables are provided as Supplementary Tables S1–S14 of the manuscript.

## Layout

```
scripts/01_analysis/     data processing, statistics and result tables
scripts/02_figures/      figure rendering (300 / 600 dpi)
docs/DATA_SOURCES.md     every external dataset, with accession
docs/ANALYSIS_ORDER.md   run order, stage by stage
docs/SCRIPT_INVENTORY.md one-line description of every script
env/                     R sessionInfo and Python package list
```

## Getting started

1. Install R 4.5.2 and Python 3.13; the exact package versions used are in `env/`.
2. Download the resources listed in `docs/DATA_SOURCES.md` and place them under `data/`.
3. Run every script **from the repository root**: paths inside the scripts are relative
   (`data/...` for input, `results/GSE268953/...` for output).
4. Run the stages in the order given in `docs/ANALYSIS_ORDER.md`.

Scripts are numbered by stage. Numbers are preserved from the working project, so they are
not contiguous; `docs/ANALYSIS_ORDER.md` is the authoritative order.

## Statistical conventions

* Peaks and genes are called at **donor level**, never at nucleus level; the donor is the
  unit of replication throughout (n = 5 per group).
* Differential accessibility uses only the 45,713 consensus regions supported by all ten
  donors (`support = 10`), which removes the missing-peak bias of per-sample peak sets.
* Two-sided tests with BH correction; where a pre-specified panel was used, both the
  panel-wide and the transcriptome-wide correction are reported.
* Effect sizes and confidence intervals accompany every test statistic quoted in the paper.

## Licence

Code: MIT (`LICENSE`). Processed tables in the manuscript: CC BY 4.0.

## Contact

Tao Liu, School of Chinese Medicine, Nanjing University of Chinese Medicine —
njzyywhx@126.com


## Revision round 2 (v1.1.0)

scripts/03_revision_rev2/ contains all analyses added in response to Reviewer 2:

- 01/01b: circadian-phase sensitivity and NR1D1/ARNTL ratio adjustment
- 02/09: power-aware complete-coupling null (500 simulations) + Figure S6
- 03: peak-support threshold sensitivity (tiers 10/8/6/4)
- 04/04b/04c + chromvar_kernel.cpp: unified chromVAR (single 45,709-peak set, 25 shared backgrounds, exact Rcpp kernel, max |diff| 2.2e-16 vs R reference)
- 05: clock motif-family clustering (redundancy-merged)
- 06-08: revised Figure 2B/2C/4C panels
- 10/11: Figure S7 sensitivity trio and 600-dpi panel re-rendering
- 14: LinkPeaks-style correlation-based peak-gene links (paired multiome)
- 15: mouse proteome concordance with curated MGI 1:1 orthologues
- 16-18: single-threshold (padj < 0.05) coupling, regulatory chain and panels
- 19: supplementary tables for reviewer-requested metadata

Revision round 3 additions (same folder, same release):

- 20/22: pooled-nuclei (merged-nuclei) sensitivity + Figure S8
- 23/23a: Figure 4a/4b rework and "Chromatin_closed" class relabel (Reviewer 3)
- 25/25_redraw: Figure 5d working model v3 (moderated causal wording)
- 26-28: final consistency pass — stale-table rebuild, supplementary PDF and zip repack (Tables S1–S21)

Reviewer 1 round additions (same folder, same release):

- 29a-33: unbiased KEGG/Reactome pathway over-representation (Table S20) and
  HGNC gene-nomenclature table (Table S21), with Figure S9
- 34/35: TSS-proximal peak coverage fraction (Table S1g, descriptive)
- 34_build_supp_pdf_v3: supplementary PDF with Tables S1–S21 index
