# Foxp1 establishes cortical layer 4 neuron identity and circuit connectivity by postmitotic enhancer activation

Analysis code for Njoku *et al.* (2026). The paper compares Foxp1 conditional knockout (cKO) and control mouse cortex using bulk RNA-seq, CUT&RUN, CUT&Tag and single-cell multiome (RNA + ATAC), along with imaging-based quantification.

## Before you start

**snakemake-templates.** Some pipelines import shared rules and configs from a path containing `.../libraries/snakemake-templates/...`. For example, `bulk_rna_seq_p7/Snakefile` does, and so does `SNAKEMAKE_RULES_DIR` in the `*.snk` files. These files are not in this repository. They live at **https://github.com/thekwanlab/snakemake-templates**. Clone that repository and point those paths at your copy.

**Paths and computing environment.** The code was run on the University of Michigan Great Lakes HPC cluster (SLURM). Expect to adapt the following:

- Absolute paths of the form `/nfs/turbo/umms-kykwan/projects/foxp1_seq/<folder>/...` refer to `<folder>/` in this repository. Paths to `.../projects/reference/...` point to reference genomes and annotations (see [External inputs](#external-inputs)).
- `setwd(...)` lines in R scripts, `project_path` in `single_cell_multiome/analysis/bonsai_clustering/settings.py`, `module load` / `ml` lines and `#SBATCH` headers are specific to our cluster.
- Run each script from inside its own folder. Most scripts use paths relative to that folder.

**Software.** See `requirements.txt`.

**Raw data.** Sequencing data are available from GEO:

| Assay | GEO accession | Folder(s) |
|---|---|---|
| CUT&RUN | [GSE358387](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358387) | `wildtype_cutnrun/` |
| CUT&Tag | [GSE358400](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358400) | `foxp1_cko_h3k4me1_cutntag/`, `foxp1_cko_h3k4me3_cutntag/` |
| RNA-seq | [GSE358388](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358388) | `bulk_rna_seq_p7/` |
| Single-cell multiome | [GSE358511](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358511) | `single_cell_multiome/` |

Put FASTQ files in a `raw_data/` folder inside the matching assay folder before running its `Snakefile`.

**Processed single-cell data.** The Bonsai cell tree for our single-cell multiome data can be explored interactively in Bonsai-scout: https://bonsai.unibas.ch/bonsai-scout/?dir=data_ak_pq5j3

## Repository layout

| Folder | What it contains |
|---|---|
| `bulk_rna_seq_p7/` | P7 bulk RNA-seq of Foxp1 cKO vs control cortex: alignment and counting, then edgeR differential expression |
| `wildtype_cutnrun/` | Wild-type Foxp1 CUT&RUN: peak calling, ChromHMM annotation, overlap with cell-type accessibility |
| `foxp1_cko_h3k4me1_cutntag/` | H3K4me1 CUT&Tag in cKO vs control: DiffBind at Foxp1 binding sites, ChromHMM, overlaps |
| `foxp1_cko_h3k4me3_cutntag/` | H3K4me3 CUT&Tag in cKO vs control: DiffBind, TSS coverage |
| `single_cell_multiome/` | 10x Multiome (Cell Ranger ARC), then clustering, Bonsai trees, pseudobulk DE and snATAC DiffBind |
| `multiomics_analysis/` | Integration of DE genes with Foxp1 binding and public ChIP/histone tracks |
| `motif_finding/` | HOMER motif analyses. Each subfolder is a separate analysis |
| `multi_tissue_time_chromhmm/` | ChromHMM state enrichment of Foxp1 peaks across tissues and timepoints |
| `misc_paper_figures/` | Figure scripts that combine outputs from several of the folders above |
| `ikenna-barrels/` | Imaging quantification (barrel placement, cell-depth distributions). Self-contained; see its own `README.md` |

## How to run

### Within a folder

1. If the folder has a `Snakefile`, run it first (`snakemake --profile <your-profile>` or similar). It turns raw FASTQs into alignments, peaks, bigwigs and counts.
2. Then run the numbered scripts **strictly in order**. Lettered steps count as separate steps: `01` → `01a` → `01b` → `01c` → `02a` → `02b` → `03` → …

Note: `foxp1_cko_h3k4me1_cutntag/01_diffbind.R` calls `01a`, `01b` and `01c` itself through `system()`.

### Across folders

Some assays use another assay's results, so run the folders in the stages below. The key shared outputs are:

- **`bulk_rna_seq_p7/tables/nex.csv`**: bulk differential expression results
- **`wildtype_cutnrun/macs2/merged.filtered.narrowPeak`**: Foxp1 binding sites
- **`wildtype_cutnrun/scaled_bdg_bigwig/merged.bw`**: Foxp1 CUT&RUN signal

#### Stage 1: no dependencies

**`bulk_rna_seq_p7/`**
- `Snakefile`: per-sample gene counts
- `01_analysis.R`: writes `tables/nex.csv`, `tables/emx.csv`, the top-5k tables and volcano and density figures
- `02_separate_logCPM.R`: writes `tables/*_groupCPM.csv`

**`wildtype_cutnrun/`**
- `Snakefile`: writes per-sample `macs2/*_peaks.filtered.narrowPeak`, the merged `macs2/merged.filtered.narrowPeak`, and `scaled_bdg_bigwig/*.bw` (including `merged.bw`)
- `01_chromhmm.ipynb`: ChromHMM annotation of the merged peaks
- `02_annotate_regions.sh`: writes `macs2/annotated.narrowPeak`
- `03_overlap_with_accessibility.ipynb`: writes `atac_overlap/foxp1_regions_accessibility_overlap.csv` (needs the cell-type accessibility BEDs; see [External inputs](#external-inputs))

#### Stage 2: depends on Stage 1

**`foxp1_cko_h3k4me1_cutntag/`** *(needs `wildtype_cutnrun` and `bulk_rna_seq_p7`)*
- `Snakefile`: writes `macs2/{ctrl,cko}_merged.filtered.broadPeak` and `scaled_bdg_bigwig/{ctrl,cko}_merged.bw`
- `01_diffbind.R`: DiffBind over the Foxp1 binding sites, which `diffbind_samples.csv` points to. It also reads `nex.csv` and writes `diffbind_files/{consensus,upDB,downDB,allDB}_sites.bed`
- `01a`, `01c`: peak heatmaps
- `01b`: writes `diffbind_files/TSS.bed` and `diffbind_files/DB_site_nearest_gene_lookup.tsv`
- `02a`, `02b`: ChromHMM annotation of up and down DB sites
- `03_counting_regions.sh`: overlaps between Foxp1 peaks and H3K4me1 peaks or DB sites
- `04a`, `04b`: write `atac_overlap/*.csv` (need the cell-type accessibility BEDs)

**`foxp1_cko_h3k4me3_cutntag/`** *(needs `wildtype_cutnrun` and `foxp1_cko_h3k4me1_cutntag`)*
- `Snakefile`: writes `macs2/{ctrl,cko}_merged.filtered.broadPeak` and `scaled_bdg_bigwig/{ctrl,cko}_merged.bw`
- `01_diffbind.R`: DiffBind over the Foxp1 binding sites. Writes `diffbind_files/{consensus,upDB,downDB}_sites.bed`
- `02_tss_coverage.sh`: needs `foxp1_cko_h3k4me1_cutntag/diffbind_files/TSS.bed`

**`single_cell_multiome/`** *(needs `bulk_rna_seq_p7`)*
- `Snakefile`: Cell Ranger ARC `count` and `aggr`. Writes `cellranger/`, `cellranger_aggr/` and `10x_metrics.csv`
- `analysis/bonsai_clustering/`: run `01` → `09c` in order. The notebooks pass data along through `intermediate_data/*.h5mu` / `*.h5ad`
  - `03a`, `03b`: compare pseudobulked whole-sample expression with `nex.csv`
  - `05a`, `05b`: pseudobulk DE per cluster. `05b` writes `figures/pseudobulk_de/cluster_lump_all_IT.csv`
  - `07b`: writes per-cluster fragment files to `atac_exports/fragments/` and creates `diffbind_samples.csv` / `diffbind_lump_samples.csv`
  - **`atac_exports/Snakefile`**: run it inside `atac_exports/` after `07b` and before `08b`. It writes `fragments_bam/` and the `fragments_RPKM_bigwig/` tracks that `08b` uses
  - `08a`–`08c`: snATAC DiffBind and figures
  - `06a`, `09b`: need the Bonsai software (see [External inputs](#external-inputs))

#### Stage 3: integration (depends on Stages 1–2)

**`multiomics_analysis/`**
- `01.R`: reads `nex.csv` and writes `files/{up,down,nochange_low,nochange_high}_gene_tss.bed` and `files/Q1–Q4_wt_expr_tss.bed`
- `02`, `03`, `03a`: deepTools matrices over those TSS sets, using the `wildtype_cutnrun` bigwigs and public bigwigs. Write to `matrices/`
- `03b`: regression on the Q2 co-binding signal
- `04_chromhmm_volcanos.ipynb`: uses `nex.csv` and the `wildtype_cutnrun` peaks

**`motif_finding/`**: the subfolders are independent of each other. Within each one, run its scripts in order.

| Subfolder | Needs |
|---|---|
| `wildtype_cutnrun/` | `wildtype_cutnrun/macs2/` peaks |
| `tss_vs_enh/gencode_annotation/`, `tss_vs_enh/refseq_annotation/` | `wildtype_cutnrun` merged peaks and bigwig. `01` writes the region files and `02` runs HOMER on them |
| `up_vs_down_tss/` | `multiomics_analysis/files/{up,down}_gene_tss.bed` and gene lists in `input_files/`. See its `README.md` |
| `foxp1_down_dars/` | snATAC down-regulated DAR BED files from `single_cell_multiome` |
| `motif_scans/` | HOMER `.motif` files placed in `motifs/` |

**`multi_tissue_time_chromhmm/`** *(needs `wildtype_cutnrun`)*
1. `chromhmm-analysis-multi.sh`: runs `chromHMM_region_analysis_organORtime_wise.py` on the Foxp1 peaks and writes `results/combined_annotation_summary.csv`
2. `chromHMM_run_chart.py`: plots that summary

**`misc_paper_figures/`**

| Script | Needs |
|---|---|
| `bulk_vs_ITpseudobulk_logfc_correlation.R` | `nex.csv` and `single_cell_multiome/.../figures/pseudobulk_de/cluster_lump_all_IT.csv` |
| `chromhmm_foxp1_x_histone_methylation_marks.sh` | `wildtype_cutnrun` peaks and both CUT&Tag `macs2/ctrl_merged.filtered.broadPeak` files |
| `histone_methylation_at_foxp1_regions.sh`, `histone_methylation_at_foxp1_regions_quartiles.sh` | `wildtype_cutnrun` peaks and bigwig, and both CUT&Tag `scaled_bdg_bigwig/ctrl_merged.bw` files |
| `csar_run_all.sh` | `wildtype_cutnrun` peaks, `foxp1_cko_h3k4me1_cutntag/diffbind_files/downDB_sites.bed` and the cell-type accessibility BEDs. Runs `scripts/*.py` and writes `figures/csar_foxp1_action/` |
| `csar_L4_motif_analysis.sh` | Run **after** `csar_run_all.sh`. It reads `figures/csar_foxp1_action/L4_IT/overlap_table.tsv` |

#### Independent

**`ikenna-barrels/`**: imaging data and R scripts, with no dependency on the sequencing analyses. See `ikenna-barrels/README.md`.

## External inputs

These files are used by the code but are not produced by it.

| Input | Used by |
|---|---|
| Cell-type-specific accessible regions (`celltype_specific_accessibility/*.sorted.bed`) from our P7 cortex single-cell multiome atlas, available at https://p7cortex.kwanlab.org/ | `wildtype_cutnrun/03`, `foxp1_cko_h3k4me1_cutntag/04a`, `04b`, `misc_paper_figures/csar_run_all.sh` |
| Public ENCODE bigwigs (`multiomics_analysis/ENCODE_data/`) | `multiomics_analysis/02`, `03` |
| Public ChIP-Atlas bigwigs (`multiomics_analysis/CHIP_ATLAS_data/`) | `multiomics_analysis/02`, `03` |
| GEO GSM7921613 (BCL11A) and GSM7921615 (FOXP1) E18 ChIP-seq bigwigs | `multiomics_analysis/02`, `03`, `03a`, `03b` |
| mm10 Cell Ranger ARC reference (`refdata-cellranger-arc-mm10-2020-A-2.0.0`) | `single_cell_multiome` |
| GENCODE vM14 annotation and TSS BED files | `bulk_rna_seq_p7`, `foxp1_cko_h3k4me1_cutntag/01b`, `multiomics_analysis`, `single_cell_multiome/08*` |
| ENCODE ChromHMM forebrain and organ annotations (e.g. ENCSR301UGN) | `*chromhmm*` notebooks and scripts |
| [Bonsai](https://github.com/dhdegroot/Bonsai-data-representation) | `single_cell_multiome/analysis/bonsai_clustering/06a`, `09b` |

## License

GNU General Public License v3.0. See `LICENSE`.
