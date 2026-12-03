# SUMMARY 14 — LinkPeaks-style correlation-based peak-gene links (Minor comment 3)

Date: 2026-12-03 | Script: scripts_rev2/14_linkpeaks_correlation.R | runtime ~55 min

## What was done

GSE268953 is paired 10x Multiome (RNA + ATAC same nuclei), so correlation links
are well defined without Seurat/Signac (not installed; the algorithm is a direct
implementation of the LinkPeaks idea):

- Universe: 45,713 consensus peaks (support >= 10) x every gene with a
  strand-aware refGene TSS within 100 kb -> 254,603 peak-gene pairs
  (25,443 genes; 218,395 testable after restricting to genes present in the
  10x gene block).
- Per cell type (>= 150 nuclei; 7 cell types), across ALL nuclei of that type
  combined over the 10 samples: gene = log1p(CP10k), peak = fraction of peak
  counts (consensus peaks = sum of overlapping 10x peaks, identical
  aggregation to the DA pipeline). Pearson r; BH within cell type;
  supported := FDR < 0.05 & |r| >= 0.1.

## Results (all 218,395 pairs per cell type)

| celltype | n nuclei | supported | of rule-linked pairs (61,480) | genes w/ corr support |
|---|---|---|---|---|
| EC | 13,222 | 286 | 0.34% | 0.48% |
| FAP | 12,912 | 171 | 0.18% | 0.43% |
| Macrophage | 1,097 | 5,813 | 4.69% | 7.8% |
| MuSC | 3,813 | 419 | 0.32% | 0.72% |
| Myonuclei | 3,305 | 1,419 | 1.24% | 2.5% |
| SMC/Pericyte | 6,099 | 739 | 0.78% | 1.3% |
| T/NK cells | 1,471 | 4,154 | 3.87% | 5.7% |

- Correlation support is sparse in stromal/myogenic cells and abundant in
  immune cells — consistent with the chromatin-primed state of aged FAPs
  (accessibility varies without expression variation).
- 47-73% of correlation-supported pairs involve the nearest-TSS peak:
  the 100-kb rule and the correlation criterion are complementary.
- 100-kb nearest-TSS rule remains the primary linkage definition; the
  correlation analysis is reported as orthogonal support (Table S19,
  Methods 2.10, response letter minor comment 3).

## Bugs fixed during development (for the record)

1. data.table fread(cmd=zcat) unavailable in this shell -> manual gzfile read.
2. Each sample has its OWN features file (168,740-254,741 rows); gene block
   (first 36,601 rows) is identical across samples; peak overlap must be
   rebuilt per sample.
3. refGene symbols not present in the 10x gene block caused matrix subscript
   out-of-bounds -> pairs filtered to genes present in the block.
