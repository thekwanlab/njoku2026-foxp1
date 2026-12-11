# Foxp1 cKO barrel cortex analysis

R scripts that compare Control/WT and Foxp1 conditional knockout (cKO) mouse somatosensory (barrel) cortex:

1. **Barrel placement**: where each barrel sits along the cortical depth axis.
2. **Cell-depth CDFs**: cumulative distributions of normalized cortical depth for each marker-defined cell type.
3. **Combined EdU CDF**: EdU-labeled cells pooled across two counting batches.

Each analysis writes figures (PDF + PNG) and a CSV of statistical test results to `results/`.

## Data

| Location | Contents | Used by |
|----------|----------|---------|
| `data/barrel-counts/` | One CSV per mouse (7 Ctrl, 6 cKO) with Y coordinates for the top and bottom of each barrel. The last two rows of each file are the pia and the bottom of the cortex. | `barrel_placement.R` |
| `data/barrel-counts/sample_metadata.csv` | Maps each barrel CSV to a sample ID and genotype. | `barrel_placement.R` |
| `data_v2/cell-counts/` | P7 cell counts as Excel workbooks, one per genotype per staining panel (`P7_<WT\|cKO>_<panel>.xlsx`). Each sheet is one mouse. In every sheet, Type 1 marks the pia/subplate boundary points; the other Types are cell types. | `cell_cdfs.R`, `edu_cdf.R` |
| `data/cell-counts/` | Older CSV export of the CUX1/CTIP2/FOG2 cell counts. Kept for reference; the current scripts don't use it. | — |

All depths are normalized to the cortical thickness of the image they came from: 0 = subplate / bottom of cortex, 1 = pia.

## Setup

Install R (4.x) and these packages:

```r
install.packages(c("tidyverse", "readxl"))
```

The cell-CDF runner script is a bash script. On Windows, run it from Git Bash, or run the `Rscript` commands it contains one at a time.

## Running the analysis

Run every command **from the repository root**. The scripts use paths relative to it. `results/` is created automatically and is not tracked by git, so rerun the scripts to regenerate it.

The three analyses are independent, so you can run them in any order. To reproduce everything:

```bash
Rscript scripts/barrel_placement.R
bash scripts/run_cell_cdfs.sh
Rscript scripts/edu_cdf.R
```

### 1. Barrel placement

```bash
Rscript scripts/barrel_placement.R
```

Takes no arguments. It draws every barrel as a vertical whisker spanning its normalized depth, grouped by mouse, with Ctrl on the left and cKO on the right. It then compares the genotypes with a Hotelling's T² test on barrel (midpoint, height). The test is run two ways: a naive version that treats every barrel as independent, and an exact permutation test that relabels genotype at the mouse level. Use the permutation p-value. The naive one is pseudoreplicated and is reported only for reference.

Sample `Ctrl1` is excluded because it was imaged at the wrong resolution.

Outputs:
- `results/barrel_placement.{pdf,png}`
- `results/barrel_placement_test_results.csv`

### 2. Cell-depth CDFs per staining panel

Run all panels:

```bash
bash scripts/run_cell_cdfs.sh
```

Or run one panel:

```bash
Rscript scripts/cell_cdfs.R <panel>
```

`<panel>` must be one of:

| Panel | Cell types | Notes |
|-------|-----------|-------|
| `CUX1_CTIP2_FOG2` | CUX1, CTIP2, FOG2 | |
| `FOXP1_RORB` | FOXP1, RORB | cKO sheets have no cells (Foxp1 is knocked out), so the plots show WT only and no test is run. |
| `ID2_EdU14.5_SOX5` | ID2, SOX5, EdU14.5, and their co-labels | Uses `P7_WT_ID2_EdU14.5_SOX5_new.xlsx` for WT (mice WT2–WT4). |
| `EDU14-R_RORA-B_RORB-G` | EDU14, RORA, RORB, and their co-labels | cKO sheets contain almost only EDU14 cells, so most cell types are WT-only. |

For each cell type, the script writes three versions of the figure to `results/cell_cdfs/<panel>/`:
- `cell_cdf_<type>_<name>.{pdf,png}`: a faint line per mouse plus a bold line for each genotype with all its cells pooled
- `..._average.{pdf,png}`: the pooled genotype lines only
- `..._selected.{pdf,png}`: only the representative mice chosen in the script (see below)

The panel also gets `cell_cdf_test_results.csv`. For each cell type it holds a naive two-sample KS test on the pooled cells and an exact permutation KS test that relabels genotype at the mouse level. A cell type that has no cells in one genotype gets NA.

### 3. Combined EdU CDF

```bash
Rscript scripts/edu_cdf.R
```

Takes no arguments. It pools EdU-labeled cells from the `ID2_EdU14.5_SOX5` panel (EdU14.5) and the `EDU14-R_RORA-B_RORB-G` panel (EDU14) and treats them as a single population. Mouse numbering restarts in each batch, so every sheet in each batch is drawn as its own faint line and is its own unit in the permutation test.

Outputs, in `results/cell_cdfs/EDU-only/`:
- `edu_cdf_combined.{pdf,png}`
- `edu_cdf_test_results.csv` (naive and permutation KS tests)

## Changing options

Each script opens with a block marked `User-adjustable settings`. You can edit that block without touching the rest of the code.

- **`barrel_placement.R`**: plot title, line thickness, the Ctrl and cKO color palettes, and the spacing between mice (`replicate_gap`) and between genotype groups (`genotype_gap`). Each mouse gets a random shade from its genotype's palette.
- **`cell_cdfs.R`**: the `panels` list. For each panel it sets:
  - `cell_type_names`: the Type number → marker name legend
  - `selected_samples`: which mice appear in the `_selected` figures, per cell type
  - `files` (optional): a different workbook filename for one genotype

  The block also sets line colors, opacity, and line widths. To add a panel, add an entry here and add its name to the loop in `scripts/run_cell_cdfs.sh`.
- **`edu_cdf.R`**: the `batches` list (which workbooks to read and which Type number is EdU in each), plus the plot title, colors, and line widths.

## Adding or updating data

- **Barrel data:** add the CSV to `data/barrel-counts/` and add a row for it in `sample_metadata.csv`.
- **Cell-count data:** keep the `P7_<WT|cKO>_<panel>.xlsx` filename pattern, or set `files` for that panel in `cell_cdfs.R`. Sheet names must start with `P7_WT` or `P7_cKO`, followed by an optional mouse number (for example `P7_WT2_...`; no number means mouse 1). Sheets with other names are skipped.
