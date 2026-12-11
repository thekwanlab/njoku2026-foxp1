setwd('/nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me1_cutntag/')
options(scipen = 15)

librarian::shelf(
  kwanlibr,
  DiffBind,
  dplyr,
  ggplot2,
  cowplot,
  latex2exp
)


THEME_COLOR = '#6628b5'
FDR_THRESHOLD = 0.05
BULK_FDR_CUTOFF = 0.05
VOLCANO_XLIM = 3
VOLCANO_YLIM = 10
ANALYSIS_METHOD = DBA_DESEQ2
FIGURES_DIR = 'diffbind_figures'
FILES_DIR = 'diffbind_files'
sample_sheet_path = 'diffbind_samples.csv'

# =======================================
# running DiffBind
# =======================================

# create DiffBind object and show diagnostics
dba.obj.samples = dba(sampleSheet = sample_sheet_path)
dba.obj.samples$config$th = FDR_THRESHOLD
dba.obj.samples$config$DataType = DBA_DATA_FRAME
dba.obj.samples$config$AnalysisMethod = ANALYSIS_METHOD
plot(dba.obj.samples)

# DO NOT PIPE - idk why it breaks
dba.obj.blacklist = dba.blacklist(dba.obj.samples)
dba.obj.count = dba.count(dba.obj.blacklist, summits = TRUE)
dba.obj.normalize = dba.normalize(dba.obj.count)
dba.obj.contrast = dba.contrast(dba.obj.normalize, reorderMeta = list(Condition="Ctrl"))
dba.obj = dba.analyze(dba.obj.contrast)
saveRDS(dba.obj, file=paste0("dba_obj_foxp1_h3k4me1.RDS"))

dba.obj = readRDS(paste0("dba_obj_foxp1_h3k4me1.RDS"))
plot(dba.obj)

# =======================================
# DiffBind results visualization
# =======================================

# Cluster samples based on ONLY the identified DB regions
plot(dba.obj, contrast=1)
dba.show(dba.obj, bContrasts = TRUE)

sites = dba.report(dba.obj, contrast = 1, th = 1)
sig.sites = sites %>% filter(FDR <= FDR_THRESHOLD)
head(sig.sites)

paste('Positive logFC:', sum(sig.sites$Fold > 0))
paste('Negative logFC:', sum(sig.sites$Fold < 0))

abs.fc.limit = sig.sites %>% pull(Fold) %>% abs() %>% max()
facet.x.lims = list(
  scale_x_continuous(limits=c(-abs.fc.limit,0)),
  scale_x_continuous(limits=c(0,abs.fc.limit))
)
sig.sites %>%
  mutate(DB.direction = if_else(Fold > 0, 'Up', 'Down')) %>%
  ggplot(aes(x=Fold)) +
  geom_density(aes(y=after_stat(count)), fill=THEME_COLOR) +
  theme_minimal() +
  facet_grid(. ~ DB.direction, scales="free_x") +
  ggh4x::facetted_pos_scales(x = facet.x.lims) +
  labs(x = TeX('$\\log_2$ FC'),
       title = TeX(paste0('Distribution of Differential H3K4me1 over Foxp1 Peaks',
                          ' [ FDR < ', FDR_THRESHOLD, ' ]')))
kwanlibr::ggsave_vector_raster(
  filename = file.path(FIGURES_DIR, 'db_fold_density'),
  width=8, height = 2, dpi=600)

sig.sites %>%
  ggplot(aes(x=Fold)) +
  geom_density(aes(y=after_stat(count)), fill=THEME_COLOR) +
  theme_minimal() +
  xlim(c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
  labs(x = TeX('$\\log_2$ FC'),
       title = TeX(paste0('Distribution of Differential H3K4me1 over Foxp1 Peaks',
                          ' [ FDR < ', FDR_THRESHOLD, ' ]')))
kwanlibr::ggsave_vector_raster(
  filename = file.path(FIGURES_DIR, 'db_fold_density_unified'),
  width=8, height = 2, dpi=600)

# dba.plotPCA returns a trellis plot. not fun to work with
# also grid.arrange is very slow. be patient
pca_nocontrast = dba.plotPCA(dba.obj, DBA_CONDITION,
                             vColors = c('grey', THEME_COLOR))
pca_nocontrast = update(pca_nocontrast, main='All Consensus Peaks')
pca_contrast = dba.plotPCA(dba.obj, DBA_CONDITION, contrast = 1,
                           vColors = c(THEME_COLOR, 'grey'))
pca_contrast = update(pca_contrast, main='Differential Binding Peaks')
gridExtra::grid.arrange(pca_nocontrast, pca_contrast, nrow=1)
# manually save this image


downsampled_nonsig_sites = sites %>%
  filter(FDR > FDR_THRESHOLD) %>%
  sample_frac(1, replace=FALSE)
volcano.sites = downsampled_nonsig_sites %>% bind_rows(sig.sites)
remove(downsampled_nonsig_sites)

volcano.sites %>%
  mutate(Fold = kwanlibr::clamp(Fold, -VOLCANO_XLIM, VOLCANO_XLIM)) %>%
  mutate(negLogFDR = -log10(FDR)) %>%
  mutate(negLogFDR = kwanlibr::clamp(negLogFDR, 0, VOLCANO_YLIM)) %>%
  mutate(FDR = if_else(FDR <= FDR_THRESHOLD, paste('<=',FDR_THRESHOLD), paste('>',FDR_THRESHOLD))) %>%
  ggplot(aes(x=Fold, y=negLogFDR, col=FDR)) +
  geom_point() +
  scale_color_manual(values=c(THEME_COLOR, 'grey'), guide='none') +
  # xlim(c(-1,1) * max(abs(volcano.sites$Fold))) +
  xlim(c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
  ylim(c(0, VOLCANO_YLIM)) +
  theme_minimal() +
  theme(aspect.ratio=1.0) +
  labs(x = TeX('$\\log_2$ FC'),
       y = TeX('$-\\log_{10}$ FDR'),
       title = paste0('cKO vs cHet  [',
                      dim(sig.sites)[1],
                      ' DB Regions FDR < ',
                      FDR_THRESHOLD,
                      ']'))
kwanlibr::ggsave_vector_raster(
  filename = file.path(FIGURES_DIR, 'db_volcano'),
  width=6, height=6, dpi = 600)

# pvals = dba.plotBox(dba.obj, vColors = c('aquamarine4','darkmagenta'))
# pvals
#
# corvals = dba.plotHeatmap(dba.obj, contrast = 1,
#                           correlations = FALSE, scale = "row")

# =======================================
# Peakset profile plots
# =======================================

# peak.profiles = dba.plotProfile(dba.obj, maxSites = 10000)
# dba.plotProfile(peak.profiles, raster_quality=8)

# unfortunately there's basically no customization we can do with profileplyr
# so we'll port the necessary data for later use with deepTools
consensus.sites = sites %>%
  mutate(Score = -log10(FDR)) %>%
  tibble::rownames_to_column('site.id') %>%
  select(Chr, Start, End, site.id, Score) %>%
  mutate(IGV.coordinate = paste0(Chr,':',Start,'-',End))
write.table(consensus.sites, file = file.path(FILES_DIR, 'consensus_sites.bed'),
            quote = FALSE, sep = '\t',
            row.names = FALSE, col.names = FALSE)

upDB.sites = sig.sites %>%
  filter(Fold > 0) %>%
  mutate(Score = -log10(FDR)) %>%
  tibble::rownames_to_column('site.id') %>%
  arrange(desc(abs(Conc_Ctrl))) %>%
  select(Chr, Start, End, site.id, Score)
write.table(upDB.sites, file = file.path(FILES_DIR, 'upDB_sites.bed'),
            quote = FALSE, sep = '\t',
            row.names = FALSE, col.names = FALSE)

downDB.sites = sig.sites %>%
  filter(Fold < 0) %>%
  mutate(Score = -log10(FDR)) %>%
  tibble::rownames_to_column('site.id') %>%
  arrange(desc(abs(Conc_Ctrl))) %>%
  select(Chr, Start, End, site.id, Score)
write.table(downDB.sites, file = file.path(FILES_DIR, 'downDB_sites.bed'),
            quote = FALSE, sep = '\t',
            row.names = FALSE, col.names = FALSE)

system(paste0('rm ', FILES_DIR, '/peak_heatmap.mat.gz'))
system('bash /nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me1_cutntag/01a_peak_heatmap.sh')

system(paste0('rm ', FILES_DIR, '/peak_heatmap_consensus_peaks.mat.gz'))
system('bigjob bash /nfs/turbo/umms-kykwan/projects/foxp1_seq/foxp1_cko_h3k4me1/01c_peak_heatmap_consensus_peaks.sh')

# =======================================
# Annotate DB regions with nearest TSS Bulk RNA seq data
# =======================================

allDB.sites = sig.sites %>%
  mutate(Score = -log10(FDR)) %>%
  tibble::rownames_to_column('site.id') %>%
  select(Chr, Start, End, site.id, Score)
write.table(allDB.sites, file = file.path(FILES_DIR, 'allDB_sites.bed'),
            quote = FALSE, sep = '\t',
            row.names = FALSE, col.names = FALSE)

system('./01b_annotate_regions.sh')
db.site.gene.lookup = read.table(file.path(FILES_DIR,"DB_site_nearest_gene_lookup.tsv"),
                                 col.names = c('site.id','gene_name'))
bulk.DE = read.csv('../bulk_rna_seq_p7/tables/nex.csv') %>%
  distinct(gene_name, .keep_all = TRUE)
bulk.DE.meets.FDR = bulk.DE %>%
  filter(FDR < BULK_FDR_CUTOFF)

db.site.bulk.data = db.site.gene.lookup %>%
  inner_join(bulk.DE, by = 'gene_name') %>%
  select(site.id, gene_name, logFC, FDR) %>%
  dplyr::rename(bulk.logFC = logFC) %>%
  dplyr::rename(bulk.FDR = FDR)
db.site.bulk.data.meets.FDR = db.site.bulk.data %>%
  filter(bulk.FDR < BULK_FDR_CUTOFF)

volcano.sites.bulk.color = volcano.sites %>%
  tibble::rownames_to_column('site.id') %>%
  mutate(site.id = as.numeric(site.id)) %>%
  inner_join(db.site.bulk.data.meets.FDR, by = 'site.id')

# color by bulk FC direction binary
db.volcano.bulk.color.binary = ggplot() +
  geom_point(data = volcano.sites %>%
               mutate(Fold = kwanlibr::clamp(Fold, -VOLCANO_XLIM, VOLCANO_XLIM)) %>%
               mutate(negLogFDR = -log10(FDR)) %>%
               mutate(negLogFDR = kwanlibr::clamp(negLogFDR, 0, VOLCANO_YLIM)),
             aes(x=Fold, y=negLogFDR),
             size = 1,
             alpha = 0.5,
             color = 'grey') +
  geom_point(data = volcano.sites.bulk.color %>%
               mutate(Fold = kwanlibr::clamp(Fold, -VOLCANO_XLIM, VOLCANO_XLIM)) %>%
               mutate(negLogFDR = -log10(FDR)) %>%
               mutate(negLogFDR = kwanlibr::clamp(negLogFDR, 0, VOLCANO_YLIM)) %>%
               mutate(bulk.logFC.direction = if_else(bulk.logFC > 0, 'Up', 'Down')),
             aes(x=Fold, y=negLogFDR, col=bulk.logFC.direction),
             size = 1.5) +
  scale_colour_manual(values=c(kwanlibr::VOLCANO_BLUE, kwanlibr::VOLCANO_RED), na.value='grey', guide='none') +
  xlim(c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
  ylim(c(0, VOLCANO_YLIM)) +
  theme_minimal() +
  theme(aspect.ratio=1.0) +
  labs(x = TeX('$\\log_2$( differential binding FC )'),
       y = TeX('$-\\log_{10}$( differential binding FDR )'),
       colour = 'bulkRNAseq FC',
       title = paste0('cKO vs cHet Differential Binding sites'))
db.volcano.bulk.color.binary
kwanlibr::ggsave_vector_raster(
  plot = db.volcano.bulk.color.binary,
  filename = file.path(FIGURES_DIR, 'db_volcano_bulk_color_binary'),
  width=6, height = 6, dpi=600)

# Add Gene Labels
top.db.volcano.labels = volcano.sites.bulk.color %>%
  mutate(negLogFDR = -log10(FDR)) %>%
  # filter(substring(gene_name, 1, 2) != 'Gm') %>%
  slice_max(negLogFDR, n=30)
db.volcano.gene.labels = db.volcano.bulk.color.binary +
  ggrepel::geom_text_repel(data = top.db.volcano.labels,
                           mapping = aes(x=Fold, y=negLogFDR, label=gene_name),
                           size = 3,
                           hjust = 'left', vjust='bottom',
                           max.overlaps = 20)
db.volcano.gene.labels
kwanlibr::ggsave_vector_raster(
  plot = db.volcano.gene.labels,
  filename = file.path(FIGURES_DIR, 'db_volcano_bulk_color_binary_gene_labels'),
  width=6, height = 6, dpi = 600)

# DB vs bulk FC violin
violin.sites.bulk.color = sig.sites %>%
  tibble::rownames_to_column('site.id') %>%
  mutate(site.id = as.numeric(site.id)) %>%
  inner_join(db.site.bulk.data, by = 'site.id')
violin.sites.bulk.color.meets.FDR = violin.sites.bulk.color %>%
  filter(bulk.FDR < BULK_FDR_CUTOFF)
violin.sites.bulk.color.meets.FDR %>%
  mutate(DB.direction = if_else(Fold > 0, 'Up', 'Down')) %>%
  ggplot(aes(x=DB.direction, y=bulk.logFC, fill=DB.direction)) +
  geom_violin() +
  scale_fill_manual(values = c(kwanlibr::VOLCANO_BLUE, kwanlibr::VOLCANO_RED), guide='none') +
  geom_point(color = 'black', alpha = 0.5,
             position = ggforce::position_jitternormal(sd_x = 0.05, sd_y=0, seed=2)) +
  theme_minimal() +
  theme(aspect.ratio=1.0) +
  labs(x = 'Differential Binding Region (jittered)',
       y = TeX('Nearest TSS Bulk RNAseq $\\log_2$ FC'),
       title = 'Nearby Gene RNAseq logFC Distribution')
kwanlibr::ggsave_vector_raster(
  filename = file.path(FIGURES_DIR, 'db_violin_bulk_FC'),
  width=6, height=6, dpi=600)

# DB vs bulk FC scatter
db.bulk.scatter.regression = glm(bulk.logFC ~ Fold, data = violin.sites.bulk.color.meets.FDR)
beta = summary(db.bulk.scatter.regression)$coefficients['Fold', 1]
p.val = summary(db.bulk.scatter.regression)$coefficients['Fold', 4]

plot_db_bulk_scatter = function(data) {
  data %>%
    ggplot(aes(x=Fold, y=bulk.logFC)) +
    geom_point(color='lightgrey') +
    geom_point(data = violin.sites.bulk.color.meets.FDR,
               color = THEME_COLOR) +
    geom_smooth(data = violin.sites.bulk.color.meets.FDR,
                method = glm,
                color = THEME_COLOR,
                se = FALSE) +
    # xlim(c(-1,1) * max(abs(violin.sites.bulk.color$Fold))) +
    # ylim(c(-1,1) * max(abs(violin.sites.bulk.color$bulk.logFC))) +
    xlim(c(-2,2)) +
    ylim(c(-3,3)) +
    theme_minimal() +
    theme(aspect.ratio=1.0) +
    labs(x = TeX('Differential Binding Region $\\log_2$FC'),
         y = TeX('Nearby Gene RNAseq $\\log_2$FC'),
         title = TeX(paste0('$\\beta_{DB.region} =', round(beta, 2), '$,',
                            '  p value = ', signif(p.val, digits=2))))
}

db.bulk.scatter.plot = violin.sites.bulk.color %>%
  mutate(Fold = kwanlibr::clamp(Fold, -2, 2)) %>%
  mutate(bulk.logFC = kwanlibr::clamp(bulk.logFC, -3, 3)) %>%
  plot_db_bulk_scatter()
db.bulk.scatter.plot
kwanlibr::ggsave_vector_raster(
  filename = file.path(FIGURES_DIR, 'db_bulk_scatter_zoomed'),
  plot = db.bulk.scatter.plot,
  width=6, height=6, dpi=600)

db.bulk.scatter.plot.with.volcano.axes = violin.sites.bulk.color %>%
  mutate(Fold = kwanlibr::clamp(Fold, -VOLCANO_XLIM, VOLCANO_XLIM)) %>%
  mutate(bulk.logFC = kwanlibr::clamp(bulk.logFC, -3, 3)) %>%
  plot_db_bulk_scatter() +
  xlim(c(-VOLCANO_XLIM, VOLCANO_XLIM)) +
  ylim(c(-VOLCANO_XLIM, VOLCANO_XLIM))
db.bulk.scatter.plot.with.volcano.axes
kwanlibr::ggsave_vector_raster(
  filename = file.path(FIGURES_DIR, 'db_bulk_scatter_with_volcano_axes'),
  plot = db.bulk.scatter.plot.with.volcano.axes,
  width=6, height=6, dpi=600)


# distribution of DB logFC, colored by DE direction
draw_logFC_density = function(df) {
  df %>%
    filter(FDR < FDR_THRESHOLD,
           bulk.FDR < FDR_THRESHOLD) %>%
    mutate(direction = ifelse(bulk.logFC > 0, "Up", "Down")) %>%
    ggplot(aes(x = Fold, y = after_stat(count), fill = direction, color = direction)) +
    geom_density(alpha = 0.4) +
    scale_fill_manual(values = c(Up = kwanlibr::VOLCANO_RED, Down = kwanlibr::VOLCANO_BLUE)) +
    scale_color_manual(values = c(Up = kwanlibr::VOLCANO_RED, Down = kwanlibr::VOLCANO_BLUE)) +
    scale_x_continuous(breaks = c(-2, 2)) +
    coord_cartesian(xlim = c(-2, 2)) +
    labs(x = "Differential Binding logFC") +
    theme_classic() +
    theme(
      aspect.ratio = 1/4,
      legend.position = "none",
      # axis.line.y = element_blank(),
      # axis.ticks.y = element_blank(),
      # axis.text.y = element_blank(),
      axis.title.y = element_blank()
    )
} 

db_de_density_plot = draw_logFC_density(violin.sites.bulk.color)
db_de_density_plot
ggsave_vector_raster(filename = file.path(FIGURES_DIR, 'logFC_density'),
                     width=9, height=3)
