setwd("~/cdkwan/foxp1_seq/single_cell_multiome/analysis/initial/")

librarian::shelf(
  kwanlibr,
  edgeR,
  ggplot2,
  ggfortify,
  dplyr,
  DescTools,
  latex2exp,
)

# ========================================
# DE analysis
# ========================================

samples = read.csv('bulkized_counts/samples.csv')
samples = samples %>%
  select(label, bulkized_counts, genotype) %>%
  rename(sampleName = label, files = bulkized_counts, group = genotype)
samples$group = factor(samples$group, levels=c('ctrl','cKO'))
design.matrix = model.matrix(~ droplevels(samples[["group"]]))
design.matrix

dge = edgeR::readDGE(samples, header=TRUE)
dge$counts = dge$counts %>% head(-5)

high_quality = edgeR::filterByExpr(dge, min.count=10)
dge = dge[ high_quality , , keep.lib.sizes=FALSE]
dge = edgeR::calcNormFactors(dge)

dge <- edgeR::estimateDisp(dge, design.matrix)
fit = edgeR::glmFit(dge, design.matrix)
lrt = edgeR::glmLRT(fit, coef = 2)
lrt$table$gene_name = rownames(lrt$table)

print(summary(limma::decideTests(lrt, p.value = 0.05)))

final.table = as.data.frame(edgeR::topTags(lrt, n=nrow(dge$counts)))
write.csv(final.table, file='figures/bulk_vs_bulkized/bulkized_scRNA_results.csv')

kwanlibr::make_volcano(
  lrt,
  figure_title = 'sc Bulkized Foxp1 cKO vs Control',
  filename = 'de_recapitulation_edgeR',
  figure_dir = 'figures/bulk_vs_bulkized',
  fdr = 0.05)


# validation with real Bulk RNA seq
bulk.results = read.csv('/nfs/turbo/umms-kykwan/projects/foxp1_seq/bulk_rna_seq_p7/tables/nex.csv')
merged.results = bulk.results %>%
  inner_join(final.table, by='gene_name', suffix=c('_bulk','_sc'))


merged.with.color = merged.results %>%
  mutate(either_significant = FDR_bulk < 0.05 | FDR_sc < 0.05) %>%
  arrange(either_significant)

model_all = glm(y ~ x + 0,
                data = merged.results %>% rename(x = logFC_bulk, y = logFC_sc))
model_significant = glm(y ~ x + 0,
                        data = merged.results %>%
                          filter(FDR_bulk < 0.05 | FDR_sc < 0.05) %>%
                          rename(x = logFC_bulk, y = logFC_sc))
model.annotation.df = data.frame(
  label = c('All Genes', 'Significant Genes'),
  coefficient = c(0.2, 0.6),
  x = 4*c(1, 1),
  y = 4*c(model_all$coefficients['x'], model_significant$coefficients['x'])
)
p = merged.with.color %>%
  ggplot(aes(x=logFC_bulk, y=logFC_sc)) +
  geom_point(aes(color=either_significant), shape=1) +
  scale_color_manual(values=c('grey','magenta'), guide='none') +
  geom_smooth(aes(group=1),
              color = 'grey40',
              formula = y ~ 0 + x,
              method=glm,
              se = FALSE) +
  geom_smooth(data = merged.with.color %>% filter(either_significant),
              aes(group=1),
              color = 'magenta3',
              formula = y ~ 0 + x,
              method=glm,
              se = FALSE) +
  annotate(geom='text',
           x = -3, y = -4*model_all$coefficients['x'] + 0.8,
           label = paste0('All Genes - Correlation = ', cor(model_all$data$x, model_all$data$y) %>% round(2))) +
  annotate(geom='text',
           x = -2, y = -4*model_significant$coefficients['x'] - 0.7,
           label = paste0('Significant Genes - Correlation = ', cor(model_significant$data$x, model_significant$data$y) %>% round(2))) +
  xlim(c(-1,1) * max(abs(merged.results$logFC_bulk))) +
  ylim(c(-1,1) * max(abs(merged.results$logFC_sc))) +
  labs(x=TeX('Bulk RNAseq $\\log_2$FC'),
       y=TeX('sc Bulkized (edgeR) $\\log_2$FC'),
       title = paste0('Bulk vs sc Bulkized (edgeR) genes\n',
                      'magenta --> significant FDR in either dataset')) +
  theme_minimal() +
  theme(aspect.ratio = 1.0)
p
kwanlibr::ggsave_vector_raster('figures/bulk_vs_bulkized/logFC_edgeR',
                               width = 6, height = 6, dpi = 600,
                               plot = p)

p +
  ggrepel::geom_label_repel(
    data = merged.with.color %>% filter(either_significant) %>% filter(FDR_bulk < 1e-5),
    aes(logFC_bulk, logFC_sc, label = gene_name),
    max.overlaps = Inf,
    box.padding = 0.5,
    size = 4,
    min.segment.length = 0,
    fill = 'white',
    fontface = 'italic',
  ) +
  geom_point(data=merged.with.color %>% filter(either_significant) %>% filter(FDR_bulk < 1e-5), col='cyan')
ggsave_vector_raster(
  filename = 'figures/bulk_vs_bulkized/logFC_edgeR_sig_labels',
  width = 6, height = 6, dpi = 600)

kens.labels = genes <- c("Rora", "Pld5", "Rorb", "Esrrg", "Stac", "Glra3", "Cadps2",
                         "Sorcs1", "Nefm", "Dock5", "Astn2", "Nefl", "Rxfp2", "Calb2",
                         "Plcxd3", "Plcxd2", "Ncam2", "Id2", "Hs3st2", "Htr2c", "Cpne4",
                         "Ptpru", "Adamts2", "Dpyd", "Glis3", "Slit3")
p +
  ggrepel::geom_label_repel(
    data = merged.with.color %>% filter(gene_name %in% kens.labels),
    aes(logFC_bulk, logFC_sc, label = gene_name),
    max.overlaps = Inf,
    force_pull = 2,
    box.padding = 0.5,
    size = 4,
    min.segment.length = 0,
    fill = 'white',
    fontface = 'italic',
  ) +
  geom_point(data=merged.with.color %>% filter(gene_name %in% kens.labels), col='cyan')
ggsave_vector_raster(
  filename = 'figures/bulk_vs_bulkized/logFC_edgeR_kens_labels',
  width = 6, height = 6, dpi = 600)

# genes left out? maybe a volcano will do
bulkize.dropouts = bulk.results %>%
  anti_join(final.table, by='gene_name')
write.csv(bulkize.dropouts, file='figures/bulk_vs_bulkized/bulkize_dropout_genes.csv')
bulkize.dropouts %>%
  mutate(logFC = kwanlibr::clamp(logFC, lower=-5, upper=5)) %>%
  mutate(negLogP = kwanlibr::clamp(-log10(PValue), lower=0, upper=40)) %>%
  mutate(significance = if_else(FDR > 0.05, 'none', if_else(logFC > 0, 'up','down'))) %>%
  ggplot(aes(x=logFC, y=negLogP, color=significance, alpha=significance)) +
  geom_point() +
  scale_color_manual(values=c(kwanlibr::VOLCANO_BLUE,'grey',kwanlibr::VOLCANO_RED), guide='none') +
  scale_alpha_manual(values=c(1.0, 0.3, 1.0), guide='none') +
  xlim(-5,5) +
  ylim(0,40) +
  labs(x = TeX('Bulk $\\log_2$FC'),
       y = TeX('$- \\log_{10}$ p-value'),
       title = 'Bulk RNA seq genes NOT in Bulkized analysis') +
  theme_minimal() +
  theme(aspect.ratio = 1.0)
kwanlibr::ggsave_vector_raster('figures/bulk_vs_bulkized/bulkize_dropouts',
                               width = 6, height = 6, dpi = 600)

# for that matter lets also do the drop in
merged.results %>%
  mutate(logFC_bulk = kwanlibr::clamp(logFC_bulk, lower=-5, upper=5)) %>%
  mutate(negLogP = kwanlibr::clamp(-log10(PValue_bulk), lower=0, upper=40)) %>%
  mutate(significance = if_else(FDR_bulk > 0.05, 'none', if_else(logFC_bulk > 0, 'up','down'))) %>%
  ggplot(aes(x=logFC_bulk, y=negLogP, color=significance, alpha=significance)) +
  geom_point() +
  scale_color_manual(values=c(kwanlibr::VOLCANO_BLUE,'grey',kwanlibr::VOLCANO_RED), guide='none') +
  scale_alpha_manual(values=c(1.0, 0.3, 1.0), guide='none') +
  xlim(-5,5) +
  ylim(0,40) +
  labs(x = TeX('Bulk $\\log_2$FC'),
       y = TeX('$- \\log_{10}$ p-value'),
       title = 'Bulk RNA seq genes IN Bulkized analysis') +
  theme_minimal() +
  theme(aspect.ratio = 1.0)
kwanlibr::ggsave_vector_raster('figures/bulk_vs_bulkized/bulkize_dropins',
                               width = 6, height = 6, dpi = 600,)

