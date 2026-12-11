# Foxp1 establishes cortical layer 4 neuron identity and circuit connectivity by postmitotic enhancer activation

Analysis code for Njoku *et al.* (2026). The paper compares Foxp1 conditional knockout (cKO) and control mouse cortex using bulk RNA-seq, CUT&RUN, CUT&Tag and single-cell multiome (RNA + ATAC), along with imaging-based quantification.

## Before you start

**snakemake-templates.** Some pipelines import shared rules and configs from a path containing `.../libraries/snakemake-templates/...`. These files live at **https://github.com/thekwanlab/snakemake-templates**. Clone that repository and point those paths at your copy.

**Paths and computing environment.** The code was run on the University of Michigan Great Lakes HPC cluster (SLURM). Expect to adapt the following:

- Absolute paths of the form `/nfs/turbo/umms-kykwan/projects/foxp1_seq/<folder>/...` refer to `<folder>/` in this repository. Paths to `.../projects/reference/...` point to reference genomes and annotations (see [External inputs](#external-inputs)).
- `setwd(...)` lines in R scripts, `project_path` in `single_cell_multiome/analysis/bonsai_clustering/settings.py`, `module load` / `ml` lines and `#SBATCH` headers are specific to our cluster.
- Run each script from inside its own folder. Most scripts use paths relative to that folder.

**Software.** See `requirements.txt`.

**Raw data.** Sequencing data are available from GEO:

| Assay | GEO accession | Relevant subfolders |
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

- `bulk_rna_seq_p7/`
- `wildtype_cutnrun/`
- 
#### Stage 2: depends on Stage 1

- `foxp1_cko_h3k4me1_cutntag/`
- `foxp1_cko_h3k4me3_cutntag/`
- `single_cell_multiome/` - note: run `atac_exports/Snakefile` after `07b`

#### Stage 3: integration (depends on Stages 1–2)

- `multiomics_analysis/`
- `motif_finding/`
- `multi_tissue_time_chromhmm/`
- `misc_paper_figures/`

## External inputs

| Input | Used by |
|---|---|
| Cell-type-specific accessible regions (`celltype_specific_accessibility/*.sorted.bed`) from our P7 cortex single-cell multiome atlas, available at https://p7cortex-bonsai.kwanlab.org/ | `wildtype_cutnrun/03`, `foxp1_cko_h3k4me1_cutntag/04a`, `04b`, `misc_paper_figures/csar_run_all.sh` |
| Public ENCODE bigwigs (`multiomics_analysis/ENCODE_data/`) | `multiomics_analysis/02`, `03` |
| Public ChIP-Atlas bigwigs (`multiomics_analysis/CHIP_ATLAS_data/`) | `multiomics_analysis/02`, `03` |
| GEO GSM7921613 (BCL11A) and GSM7921615 (FOXP1) E18 ChIP-seq bigwigs | `multiomics_analysis/02`, `03`, `03a`, `03b` |
| mm10 Cell Ranger ARC reference (`refdata-cellranger-arc-mm10-2020-A-2.0.0`) | `single_cell_multiome` |
| GENCODE vM14 annotation and TSS BED files | `bulk_rna_seq_p7`, `foxp1_cko_h3k4me1_cutntag/01b`, `multiomics_analysis`, `single_cell_multiome/08*` |
| ENCODE ChromHMM forebrain and organ annotations (e.g. ENCSR301UGN) | `*chromhmm*` notebooks and scripts |
| [Bonsai](https://github.com/dhdegroot/Bonsai-data-representation) | `single_cell_multiome/analysis/bonsai_clustering/06a`, `09b` |

## License

GNU General Public License v3.0. See `LICENSE`.
