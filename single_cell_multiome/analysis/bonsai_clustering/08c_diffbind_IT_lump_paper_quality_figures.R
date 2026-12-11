setwd('/nfs/turbo/umms-kykwan/projects/foxp1_seq/single_cell_multiome/analysis/bonsai_clustering/')
options(scipen = 15)

librarian::shelf(
  kwanlibr,
  DiffBind,
  dplyr,
  ggplot2,
  cowplot,
  latex2exp
)


THEME_COLOR = '#3a9b19'
FDR_THRESHOLD = 0.05
BULK_FDR_CUTOFF = 0.05
VOLCANO_XLIM = 1
VOLCANO_YLIM = 6
ANALYSIS_METHOD = DBA_DESEQ2
FIGURES_DIR = 'figures/pseudobulk_da_all_IT_paper_ready'
FILES_DIR = FIGURES_DIR
sample_sheet_path = 'diffbind_samples.csv'

# =======================================
# running DiffBind
# =======================================

# lumps
lump_sample_sheet_path = 'diffbind_lump_samples.csv'
lump_samples = read.csv(lump_sample_sheet_path)
lump = 'all_IT'

# create DiffBind object and show diagnostics
dba.obj.samples = dba(sampleSheet = lump_samples %>% filter(Tissue == lump))
dba.obj.samples$config$th = FDR_THRESHOLD
dba.obj.samples$config$DataType = DBA_DATA_FRAME
dba.obj.samples$config$AnalysisMethod = ANALYSIS_METHOD

# DO NOT PIPE - idk why it breaks
dba.obj.blacklist = dba.blacklist(dba.obj.samples)
dba.obj.count = dba.count(dba.obj.blacklist, filter=10, summits = TRUE)
dba.obj.normalize = dba.normalize(dba.obj.count)
dba.obj.contrast = dba.contrast(dba.obj.normalize, minMembers=2, reorderMeta = list(Condition="ctrl"))
dba.obj = dba.analyze(dba.obj.contrast)

# Plotting
kwanlibr::make_diffbind_volcano_plot(
  dba.obj,
  figure_title = paste(lump, 'Lump Differential Accessibility'),
  save_name = paste0('volcano_lump_',lump),
  save_directory = FIGURES_DIR,
  xdiff = VOLCANO_XLIM, ymax = VOLCANO_YLIM,
  fdr_threshold = FDR_THRESHOLD,
  color = c('grey', THEME_COLOR)
)

related_DE_results = paste0('figures/pseudobulk_de/cluster_lump_', lump, '.csv')
if (file.exists(related_DE_results)) {
  merged_DE_DA = kwanlibr::merge_diffbind_with_DE(
    dba.obj,
    DE_file_path = related_DE_results,
    tss_file_path = '/nfs/turbo/umms-kykwan/projects/reference/tss/TSS_mm10_gencode.bed',
    save_directory = paste0(FILES_DIR)
  )
  merged_DE_DA = merged_DE_DA %>%
    mutate(site.id = paste0(Chr,':',Start,'-',End))
  write.csv(
    merged_DE_DA,
    file = paste0(FIGURES_DIR, '/data_merged_DE_DA_lump_',lump,'.csv'),
    row.names=FALSE, col.names = TRUE)

  p = kwanlibr::make_diffbind_volcano_plot_from_merged(
    merged_DE_DA,
    figure_title = paste(lump, 'DE and DA (FDR <=', FDR_THRESHOLD, ')'),
    save_directory = FIGURES_DIR,
    save_name = paste0('merged_volcano_lump_', lump),
    xdiff = VOLCANO_XLIM,
    ymax = VOLCANO_YLIM,
    DB_fdr_cutoff = FDR_THRESHOLD,
    DE_fdr_cutoff = FDR_THRESHOLD
  )
  p = p + ggrepel::geom_text_repel(
    data = merged_DE_DA %>%
      filter(DB.FDR < FDR_THRESHOLD, DE.FDR < FDR_THRESHOLD) %>%
      mutate(negLogFDR = -log10(DB.FDR)),
    mapping = aes(x = DB.logFC, y = negLogFDR, label = gene_name),
    max.overlaps = 30, force = 3,
    nudge_y = 0.5
  )
  kwanlibr::ggsave_vector_raster(
    filename = paste0(FIGURES_DIR, '/merged_volcano_lump_',lump),
    width = 8, height = 6, dpi = 600,
    plot = p
  )
}

# ========================================
# Distribution of logFC
# ========================================

draw_logFC_density = function(df) {
  df %>%
    filter(DB.FDR < FDR_THRESHOLD) %>%
    ggplot(aes(x = DB.logFC, y = after_stat(count))) +
    geom_density(alpha = 0.4, fill = THEME_COLOR, color = THEME_COLOR) +
    scale_x_continuous(breaks = c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
    coord_cartesian(xlim = c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
    labs(x = "logFC") +
    theme_classic() +
    theme(
      aspect.ratio = 1/4,
      legend.position = "none",
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_blank()
    )
} 

all_da_density_plot = draw_logFC_density(merged_DE_DA)
all_da_density_plot
ggsave_vector_raster(filename = 'figures/all_sites_logFC_density',
                     width=9, height=3)


# distribution of DA logFC, colored by DE direction
draw_split_logFC_density = function(df) {
  df %>%
    filter(!is.na(gene_name)) %>%
    filter(DB.FDR < FDR_THRESHOLD & DE.FDR < FDR_THRESHOLD) %>%
    mutate(direction = ifelse(DE.logFC > 0, "Up", "Down")) %>%
    ggplot(aes(x = DB.logFC, y = after_stat(count), fill = direction, color = direction)) +
    geom_density(alpha = 0.4) +
    scale_fill_manual(values = c(Up = kwanlibr::VOLCANO_RED, Down = kwanlibr::VOLCANO_BLUE)) +
    scale_color_manual(values = c(Up = kwanlibr::VOLCANO_RED, Down = kwanlibr::VOLCANO_BLUE)) +
    scale_x_continuous(breaks = c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
    coord_cartesian(xlim = c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
    labs(x = "Differential Accessibility logFC") +
    theme_classic() +
    theme(
      aspect.ratio = 1/4,
      legend.position = "none",
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_blank()
    )
} 

da_de_density_plot = draw_split_logFC_density(merged_DE_DA)
da_de_density_plot
ggsave_vector_raster(filename = file.path(FIGURES_DIR, 'da_de_logFC_density'),
                     width=9, height=3)
