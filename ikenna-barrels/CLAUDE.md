# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Repository Overview

This is a neuroscience research data repository containing quantitative microscopy measurements from rodent somatosensory (barrel) cortex experiments. Raw CSV data lives in `data/`; R visualization scripts live in `scripts/`; output figures and reports go to `results/`.

## Data Organization

```
data/
├── barrel-counts/   # Morphological barrel measurements (13 CSVs, ~379 rows)
└── cell-counts/     # Cell-level spatial measurements (10 CSVs, ~8,590 rows)
```

**Genotype groups:**
- `Ctrl` / `cHt` — Control / Control Heterozygous samples
- `cKO` — Conditional Knockout samples

**Cell count files** use a `Results` or `merged` filename suffix depending on genotype.

## CSV Schema

All files share the same column layout:

| Column | Description |
|--------|-------------|
| Type, Slice | Sample/anatomical classification |
| X, Y | Pixel-space coordinates |
| Value | Measured intensity or count |
| C-pos, Z-pos, T-pos | Channel, Z-depth, time indices (mostly 1 — single time point) |
| X(micron), Y(micron), Z(micron) | Physical coordinates in micrometers |

**Marker channels in cell-count files:** CUX1-G (green), CTIP2-R (red), FOG2-B (blue)

## Project Goal

Two R visualizations comparing Control (Ctrl) vs Conditional Knockout (cKO) mice. Sample metadata is tracked in `data/sample_metadata.csv` (13 samples: 7 Ctrl, 6 cKO).

## Running the Scripts

Run from the project root directory:

```bash
Rscript scripts/barrel_placement.R   # Visualization 1
bash scripts/run_cell_cdfs.sh        # Visualization 2, all staining panels
Rscript scripts/cell_cdfs.R <panel>  # Visualization 2, one panel
```

Output goes to `results/` (created automatically). Dependencies: tidyverse.

## Visualization 1 — Barrel Placement (`scripts/barrel_placement.R`)

Whisker plot showing normalized barrel positions across all samples.

**Data parsing (`data/barrel-counts/`):**
- Each CSV has N barrels followed by 2 image-boundary rows at the end
- Every pair of rows with the same `Type` = one barrel (first row = bottom Y, second row = top Y)
- The 2nd-to-last row = `image_top` Y (pia, top of brain, smaller pixel Y); the last row = `image_bottom` Y (bottom of cortex, larger pixel Y)
- Raw pixel Y increases downward, so pia has the smallest Y value in the image
- Normalization: `(image_bottom - Y) / (image_bottom - image_top)` → 0 at cortex bottom, 1 at pia

**Plot design:**
- Y axis: labeled "subplate" at 0 and "pia" at 1, no intermediate ticks
- X axis: each barrel is its own column; barrels are grouped by sample, all Ctrl samples left, all cKO samples right; one x-axis tick per sample centered under its barrels; configurable gap between samples and between genotype groups
- Each barrel = vertical whisker with end caps (like a box plot without the box)
- Colors: each sample gets a randomly assigned shade sampled from its genotype's hue arc (Ctrl: blue→teal→green; cKO: red→orange→brown); no legend

**User-adjustable constants** (top of script, safe to edit without touching logic):
- `plot_title`, `line_thickness`
- `ctrl_palette`, `cKO_palette` — hex color stops passed to `colorRampPalette`
- `replicate_gap` — extra space between samples within a genotype, in barrel-widths
- `genotype_gap` — visual gap between Ctrl and cKO groups, in barrel-widths

## Visualization 2 — Cell CDFs (`scripts/cell_cdfs.R`)

Cumulative distributions of normalized cortical depth per cell type, WT vs cKO.

**Data (`data_v2/cell-counts/`):** one XLSX workbook per genotype per staining panel, `P7_<WT|cKO>_<panel>.xlsx`; each sheet is one replicate. Mouse IDs are parsed from sheet names (`P7_WT2_...` → `WT2`; no number → replicate 1). Type 1 = Min/Max boundary in every panel; the two Type-1 rows come in no fixed order — smaller Y = pia, larger Y = subplate. Columns beyond the first 11 (a legend on one sheet per workbook) are ignored.

**Panels** (the script takes one as its argument; `scripts/run_cell_cdfs.sh` loops over all three):
- `CUX1_CTIP2_FOG2` — 2 CUX1, 3 CTIP2, 4 FOG2
- `FOXP1_RORB` — 2 FOXP1, 3 RORB. cKO sheets contain no cells (Foxp1 knockout), so plots are WT-only and the KS test is skipped
- `ID2_EdU14.5_SOX5` — 2 ID2, 3 SOX5, 4 EdU14.5, 5 ID2+EdU14.5, 6 SOX5+EdU14.5, 7 SOX5+ID2+EdU14.5. WT workbook is `P7_WT_ID2_EdU14.5_SOX5_new.xlsx` (replicates WT2–WT4, no WT1)
- `EDU14-R_RORA-B_RORB-G` — 2 EDU14, 3 RORA, 4 RORB, 5 EDU14+RORA, 6 EDU14+RORB, 7 EDU14+RORA+RORB, 8 RORA+RORB. cKO sheets contain almost only EDU14 cells, so most types are WT-only

Per-panel Type legend (`cell_type_names`), `selected_samples`, and an optional per-genotype `files` filename override live in the `panels` list at the top of the script. Sheets whose names don't start with `P7_WT`/`P7_cKO` (e.g. an empty `Sheet1`) are skipped. Extra columns such as `Cell counts` are ignored.

**Outputs per cell type** (`results/cell_cdfs/<panel>/cell_cdf_<id>_<name>[_average|_selected].{pdf,png}`, `+` → `_` in filenames):
- all: faint per-replicate lines + bold pooled genotype line
- `_average`: pooled genotype lines only
- `_selected`: only the replicates listed in `selected_samples`, solid lines colored by genotype

Also writes `results/cell_cdfs/<panel>/cell_cdf_test_results.csv` (naive KS + exact mouse-level permutation KS) when both genotypes have cells; a cell type with no cells in one genotype gets NA rows. Dependencies: tidyverse, readxl.

## Combined EdU CDF (`scripts/edu_cdf.R`)

`Rscript scripts/edu_cdf.R` pools EdU cells across two counting batches: `ID2_EdU14.5_SOX5` (Type 4, EdU14.5) and `EDU14-R_RORA-B_RORB-G` (Type 2, EDU14); EdU14 and EdU14.5 are treated as one population. The per-batch EdU Type and workbook names live in the `batches` list at the top of the script. Mouse IDs restart in each batch, so each batch's sheet is its own faint background line; the bold line pools all cells per genotype. Output: `results/cell_cdfs/EDU-only/edu_cdf_combined.{pdf,png}` plus `edu_cdf_test_results.csv` (naive KS + exact permutation KS, permuting genotype across replicate sheets, each batch's sheet one unit).
