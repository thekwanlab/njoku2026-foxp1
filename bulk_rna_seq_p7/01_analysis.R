setwd('/nfs/turbo/umms-kykwan/projects/foxp1_seq/bulk_rna_seq_p7')

librarian::shelf(
  kwanlibr,
  edgeR,
  ggplot2,
  ggfortify,
  dplyr,
  DescTools
)

# ========================================
# DE analysis
# ========================================

gtf = kwanlibr::get_gtf(gtf='/nfs/turbo/umms-kykwan/projects/reference/gtf/gencode.vM14.primary_assembly.ERCC.annotation.gtf')

samples = read.csv('DemuxStats_10667-ML.csv')
samples[['treatment']] = factor(c(rep('nex-cKO',4), rep('CTRL',3), rep('emx-cKO',4), 'CTRL'))
samples[['sample_no']] = c('S24','S25','S26','S27', 'S33','S34','S35', 'S28','S29','S30','S31','S32')
samples[['filepath']] = paste0('counts_ercc/', samples$Sample_ID, '_', samples$sample_no, '.tsv')
samples[,c('treatment', 'filepath')]


# Nex Cre cKO analysis 
nex.samples = kwanlibr::subset_samples(samples, 'treatment', 'nex', 'CTRL')
nex.edger = kwanlibr::perform_edger(sampleTable = nex.samples, 
                                    fileCol = 'filepath',
                                    idCol = 'Sample_ID',
                                    condCol = 'treatment',
                                    gtf = gtf,
                                    saveName = 'tables/nex')
capture.output(summary(limma::decideTests(nex.edger, p.value = 0.01)),
               file='tables/nex_significance_count.txt')

kwanlibr::make_volcano(nex.edger, 'Nex-cKO vs Ctrl',
                       figure_dir = 'figures', filename = 'nex_volcano')

ikennas.labels = c('Rora', 'Rorb', 'Id2', 'Sema7a', 'Satb1', 'Bcl11a', 'Pantr1', 'Unc5d', 
                   'Zbtb20', 'Astn2', 'Nov', 'Alk', 'Stac', 'Htr2c', 'Slit3', 'Asic2')
# try to space out labels more? or make font size smaller?
kwanlibr::make_volcano(nex.edger, 'Nex-cKO vs Ctrl',
                       figure_dir = 'figures', filename = 'nex_volcano_ikennas_labels',
                       label_genes = ikennas.labels)

all.nex.sig.labels = edgeR::topTags(nex.edger, n = nrow(lrt$table))$table %>%
  filter(FDR <= 1e-5) %>%
  pull(gene_name)
kwanlibr::make_volcano(nex.edger, 'Nex-cKO vs Ctrl',
                       figure_dir = 'figures', filename = 'nex_volcano_all_sig_labels',
                       label_genes = all.nex.sig.labels)

kens.labels = genes <- c("Rora", "Pld5", "Rorb", "Esrrg", "Stac", "Glra3", "Cadps2", 
                         "Sorcs1", "Nefm", "Dock5", "Astn2", "Nefl", "Rxfp2", "Calb2", 
                         "Plcxd3", "Plcxd2", "Ncam2", "Id2", "Hs3st2", "Htr2c", "Cpne4", 
                         "Ptpru", "Adamts2", "Dpyd", "Glis3", "Slit3")
kwanlibr::make_volcano(nex.edger, 'Nex-cKO vs Ctrl',
                       figure_dir = 'figures', filename = 'nex_volcano_kens_labels',
                       label_genes = kens.labels)
kwanlibr::ggsave_vector_raster('figures/volcano_nex_volcano_kens_labels',
                               width=8, height=8)

# Emx Cre cKO analysis 
emx.samples = kwanlibr::subset_samples(samples, 'treatment', 'emx', 'CTRL')
emx.edger = kwanlibr::perform_edger(sampleTable = emx.samples, 
                                    fileCol = 'filepath',
                                    idCol = 'Sample_ID',
                                    condCol = 'treatment',
                                    gtf = gtf,
                                    saveName = 'tables/emx')
capture.output(summary(limma::decideTests(emx.edger, p.value = 0.01)),
               file='tables/emx_significance_count.txt')

kwanlibr::make_volcano(emx.edger, 'Emx-cKO vs Ctrl',
                       figure_dir = 'figures', filename = 'emx_volcano')

all.emx.sig.labels = edgeR::topTags(emx.edger, n = nrow(lrt$table))$table %>%
  filter(FDR <= 1e-7) %>%
  pull(gene_name)
kwanlibr::make_volcano(emx.edger, 'Emx-cKO vs Ctrl',
                       figure_dir = 'figures', filename = 'emx_volcano_all_sig_labels',
                       label_genes = all.emx.sig.labels)

kwanlibr::make_volcano(emx.edger, 'Emx-cKO vs Ctrl',
                       figure_dir = 'figures', filename = 'emx_volcano_kens_labels',
                       label_genes = kens.labels)
kwanlibr::ggsave_vector_raster('figures/volcano_emx_volcano_kens_labels',
                               width=8, height=8)

# ========================================
# Validation with random shuffling
# ========================================
# both of the Emx and Nex volcano plots look too symmetrical, makes me think
# theres some statistical anomaly going on. Steal Satchit's random shuffling code

shuffled_samples = data.frame(nex.samples)
shuffling_num_DE = apply(combn(1:8, 4)[,1:35], MARGIN=2, FUN=function(indices) {
  shuffled_samples$shuffle_group = factor(ifelse(1:8 %in% indices, 'group1', 'group2'))
  shuffled_edger = kwanlibr::perform_edger(sampleTable = shuffled_samples, 
                                           fileCol = 'filepath',
                                           idCol = 'Sample_ID',
                                           condCol = 'shuffle_group',
                                           gtf = gtf)
  directions = summary(limma::decideTests(shuffled_edger, p.value = 0.001))
  num_DE = directions['Down',1] + directions['Up',1]
  return(num_DE)
})
hist(shuffling_num_DE)
# nevermind. not an issue. this is real


# ========================================
# analysis between the cre lines
# ========================================
FDR_THRESHOLD = 0.01

emx.de = read.csv('tables/emx.csv') %>%
  select(gene_name, logFC, FDR) %>%
  distinct(gene_name, .keep_all=TRUE)
nex.de = read.csv('tables/nex.csv') %>%
  select(gene_name, logFC, FDR) %>%
  distinct(gene_name, .keep_all=TRUE)
union.de = emx.de %>% inner_join(nex.de, by='gene_name', suffix=c('.emx','.nex')) %>%
  filter(FDR.emx < FDR_THRESHOLD | FDR.nex < FDR_THRESHOLD)
intersection.de = union.de %>% filter(FDR.emx < FDR_THRESHOLD & FDR.nex < FDR_THRESHOLD)

ccc = DescTools::CCC(union.de[['logFC.emx']], union.de[["logFC.nex"]])$rho.c$est

intersection.size = dim(intersection.de)[1]
union.size = dim(union.de)[1]
paste('Intersection ==', intersection.size)
paste('Union        ==', union.size)
paste('Jaccard      ==', intersection.size / union.size)
paste('CCC          ==', ccc)

ccc.plot = union.de %>%
  mutate(direction = case_when(
    logFC.emx > 0 & logFC.nex > 0 ~ "up",
    logFC.emx < 0 & logFC.nex < 0 ~ "down",
    TRUE ~ "discordant"
  )) %>%
  arrange(direction == "discordant") %>%
  ggplot(aes(x=logFC.emx, y=logFC.nex)) +
  theme_minimal() +
  geom_point(aes(color=direction)) +
  scale_color_manual(values = c(up = kwanlibr::VOLCANO_RED,
                                down = kwanlibr::VOLCANO_BLUE,
                                discordant = "black")) +
  geom_abline(slope=1, color='grey', linetype='dashed') +
  labs(title = paste0('logFC using Nex-cre vs Emx-cre',
                      '\n',union.size,' genes with <',FDR_THRESHOLD,' FDR')) +
  annotate('text', x=2, y=-4, label=paste0('CCC = ',round(ccc, 3)),
           color = "black", size = 5) +
  coord_fixed(xlim = c(-6,6), ylim=c(-6,6))
ccc.plot

kwanlibr::ggsave_vector_raster(
  'figures/nex_vs_emx_correlation', 
  width=6, height=5,
  plot = ccc.plot)

ccc.plot +
  ggrepel::geom_label_repel(
    data = union.de %>% filter(FDR.emx < 1e-7 & FDR.nex < 1e-5),
    aes(logFC.emx, logFC.nex, label = gene_name),
    max.overlaps = Inf,
    box.padding = 0.5,
    size = 4,
    min.segment.length = 0,
    fill = 'white',
    fontface = 'italic',
  ) +
  geom_point(data=union.de %>% filter(FDR.emx < 1e-7 & FDR.nex < 1e-5), col='cyan')
ggsave_vector_raster(
  filename = 'figures/nex_vs_emx_correlation_all_sig_labels',
  width = 6, height = 5)

ccc.plot +
  ggrepel::geom_label_repel(
    data = union.de %>% filter(gene_name %in% kens.labels),
    aes(logFC.emx, logFC.nex, label = gene_name),
    max.overlaps = Inf,
    box.padding = 0.5,
    size = 4,
    min.segment.length = 0,
    fill = 'white',
    fontface = 'italic',
  ) +
  geom_point(data=union.de %>% filter(gene_name %in% kens.labels), col='cyan')
ggsave_vector_raster(
  filename = 'figures/nex_vs_emx_correlation_kens_labels',
  width = 9, height = 8)

# Inter-Cre analysis
# IMPORTANT - I have already verified that this produces a "Nex vs Emx" volcano,
# not "emx vs nex"
intercre.samples = kwanlibr::subset_samples(samples, 'treatment', 'nex', 'emx')
intercre.edger = kwanlibr::perform_edger(sampleTable = intercre.samples, 
                                    fileCol = 'filepath',
                                    idCol = 'Sample_ID',
                                    condCol = 'treatment',
                                    gtf = gtf,
                                    saveName = 'tables/intercre')
kwanlibr::make_volcano(intercre.edger, 'Nex-cKO vs Emx-cKO',
                       figure_dir = 'figures', filename = 'intercre')

# ========================================
# Distribution of logFC
# ========================================

draw_logFC_density = function(df) {
  df %>%
    filter(FDR < FDR_THRESHOLD) %>%
    mutate(direction = ifelse(logFC > 0, "Up", "Down")) %>%
    ggplot(aes(x = logFC, y = after_stat(count), fill = direction, color = direction)) +
    geom_density(alpha = 0.4) +
    scale_fill_manual(values = c(Up = kwanlibr::VOLCANO_RED, Down = kwanlibr::VOLCANO_BLUE)) +
    scale_color_manual(values = c(Up = kwanlibr::VOLCANO_RED, Down = kwanlibr::VOLCANO_BLUE)) +
    scale_x_continuous(breaks = c(-5, 5)) +
    coord_cartesian(xlim = c(-5, 5)) +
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

emx_density_plot = draw_logFC_density(emx.de)
ggsave_vector_raster(filename = 'figures/emx_logFC_density',
                     width=9, height=3)

nex_density_plot = draw_logFC_density(nex.de)
ggsave_vector_raster(filename = 'figures/nex_logFC_density',
                     width=9, height=3)

# ========================================
# Samples PCA
# ========================================

sampleTable = samples %>% 
  select(Sample_ID, filepath, treatment) %>%
  rename(sampleName = Sample_ID, files = filepath, condition = treatment)
dge = edgeR::readDGE(sampleTable)
samples_expression = as.matrix.DGEList(dge) %>% t() %>% unname()
rownames(samples_expression) = samples[['sample_no']]
pca_res = prcomp(samples_expression)
pca_res %>%
  autoplot(data=samples, color='treatment', label=TRUE, size=0) +
  labs(title = 'PCA of samples') +
  coord_fixed()
kwanlibr::ggsave_vector_raster(
  'figures/samples_pca', 
  width=6, height=6)

# sample 33 looks like a bit of an outlier. what if we remove it? 
nex.samples.drop33 = kwanlibr::subset_samples(samples, 'treatment', 'nex', 'CTRL') %>%
  filter(sample_no != 'S33')
nex.edger.drop33 = kwanlibr::perform_edger(sampleTable = nex.samples.drop33, 
                                    fileCol = 'filepath',
                                    idCol = 'Sample_ID',
                                    condCol = 'treatment',
                                    gtf = gtf,
                                    saveName = 'tables/nex_dropS33')
nex.nodrop.de = read.csv('tables/nex_top5k.csv') %>%
  select(gene_name, logFC, FDR) %>%
  filter(FDR < 0.05)
nex.drop.de = read.csv('tables/nex_dropS33_top5k.csv') %>%
  select(gene_name, logFC, FDR) %>%
  filter(FDR < 0.05)
nex.common.de = nex.nodrop.de %>% inner_join(nex.drop.de, by='gene_name', suffix=c('.nodrop','.drop'))

de.intersection = intersect(nex.nodrop.de$gene_name, nex.drop.de$gene_name)
de.union = union(nex.nodrop.de$gene_name, nex.drop.de$gene_name)
ccc = DescTools::CCC(nex.common.de[['logFC.nodrop']], nex.common.de[["logFC.drop"]])$rho.c$est

paste('Intersection ==', length(de.intersection))
paste('Union        ==', length(de.union))
paste('Jaccard      ==', length(de.intersection) / length(de.union))
paste('CCC          ==', ccc)

emx.samples.drop33 = kwanlibr::subset_samples(samples, 'treatment', 'emx', 'CTRL') %>%
  filter(sample_no != 'S33')
emx.edger.drop33 = kwanlibr::perform_edger(sampleTable = emx.samples.drop33, 
                                           fileCol = 'filepath',
                                           idCol = 'Sample_ID',
                                           condCol = 'treatment',
                                           gtf = gtf,
                                           saveName = 'tables/emx_dropS33')

# conclusion - dropping S33 makes no difference in fold change values other than
# being less confident about the results due to smaller N
