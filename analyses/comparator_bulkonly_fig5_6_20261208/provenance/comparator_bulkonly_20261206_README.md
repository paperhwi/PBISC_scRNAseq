# Bulk2SC and bulk2scDiff cells with the PBiSC Fig. 5–6 reference

Cells from two other bulk-to-single-cell generators, made for the same bulk-only samples and with the same five
paired reference donors as the PBiSC cells of Fig. 5–6. They are meant for the same annotation and rare-population
analysis.

| Cohort | Reference donors (same as PBiSC) | Bulk-only samples | Cells per sample |
|---|---|---|---|
| Sepsis (Ye 2026) | Res-S177, Skin-S46, Res-S174, HC16, HC12 (3 sepsis : 2 control) | 122 | 4,000 |
| COVID-19 (Imperial) | C31_1304, C197_2605, C237_2805, C240_2905, C85_2004 (1 positive : 4 negative) | 164 | 4,000 |

## Files (one folder per cohort)

- `bulk2sc_<cohort>_fig5ref_K4000.h5ad`: Bulk2SC (Kim et al., PLoS Comput. Biol. 2026).
- `bulk2scdiff_cal_<cohort>_fig5ref_K4000.h5ad`: bulk2scDiff (Xiao & Raue, bioRxiv 2026), given the bulk after the
  paper's paired calibration. **This is the main bulk2scDiff file.**
- `bulk2scdiff_measured_<cohort>_fig5ref_K4000.h5ad`: bulk2scDiff given the measured bulk as it is. Optional.
- `samples.csv`: the same sample table as the PBiSC delivery.
- `*.RECEIPT.json`: SHA-256 and read-back checks. `SHA256SUMS` covers every file.

## Format

The same layout as the PBiSC Fig. 5–6 h5ad files:

- `X`: int32 generated counts, not normalized.
- 6,000 genes in the same order (`var` index Ensembl ID, `gene_symbol`).
- `obs`: the same sample columns, plus `method` and `generated_cell_index`.
- No cell-type labels.

Genes outside a method's modelled set are zero. Bulk2SC models 5,975 genes in sepsis and 5,927 in COVID-19.
bulk2scDiff keeps 5,477 and 5,187 after the authors' gene filter (genes detected in at least three reference cells).

## What differs from PBiSC

- Both methods were trained from scratch on the five reference donors' cells with the authors' settings. They use
  no pretraining corpus.
- Bulk2SC estimates cell-type proportions from the bulk (TAPE), then samples cells type by type from a model trained
  on the labelled reference cells. The bulk reaches its cells only through these proportions.
- bulk2scDiff conditions every cell on the bulk profile.

These files are for comparison and are not in the manuscript.
