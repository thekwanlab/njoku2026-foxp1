setwd("~/cdkwan/foxp1_seq/single_cell_multiome/analysis/bonsai_clustering/")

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

samples = read.csv('pseudobulk_clusters_counts/pseudobulk_metadata.csv')
samples = samples %>%
  rename(sampleName = label, files = filepath, group = genotype, cluster = printer_friendly_bonsai_name)
samples$group = factor(samples$group, levels=c('ctrl','cKO'))

clusters = samples$cluster %>% unique()
lrts = sapply(clusters, FUN = function(celltype) {
  cluster.samples = samples %>% filter(cluster == celltype)

  readDGE.samples = cluster.samples %>% select(sampleName, files, group)
  dge = edgeR::readDGE(cluster.samples, header=TRUE)
  dge$counts = dge$counts %>% head(-5)

  high_quality = edgeR::filterByExpr(dge, min.count=10)
  dge = dge[ high_quality , , keep.lib.sizes=FALSE]
  dge = edgeR::calcNormFactors(dge)

  design.matrix = model.matrix(~ droplevels(cluster.samples[["group"]]))
  print(design.matrix)
  dge <- edgeR::estimateDisp(dge, design.matrix)

  fit = edgeR::glmFit(dge, design.matrix)
  lrt = edgeR::glmLRT(fit, coef = 2)
  lrt$table$ctrl.logCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 0] %>%
    rowMeans() %>% as.vector()
  lrt$table$cKO.logCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 1] %>%
    rowMeans() %>% as.vector()

  final.table = as.data.frame(edgeR::topTags(lrt, n=nrow(dge$counts)))
  final.table$gene_name = rownames(final.table)
  write.csv(final.table, file=paste0('figures/pseudobulk_de/cluster_',celltype,'.csv'))

  kwanlibr::make_volcano(
    lrt,
    figure_title = paste0(celltype, '\nFoxp1 cKO vs Control'),
    filename = paste0('cluster_',celltype),
    figure_dir = 'figures/pseudobulk_de/',
    fdr = 0.05)

  lrt
})


# cluster lumps
lump.samples = read.csv('pseudobulk_clusters_counts/lump_pseudobulk_metadata.csv')
lump.samples = lump.samples %>%
  rename(sampleName = label, files = filepath, group = genotype, lump = lump_name)
lump.samples$group = factor(lump.samples$group, levels=c('ctrl','cKO'))

lumps = lump.samples$lump %>% unique()
lrts = sapply(lumps, FUN = function(cluster) {
  cluster.samples = lump.samples %>% filter(lump == cluster)
  
  dge = edgeR::readDGE(cluster.samples, header=TRUE)
  dge$counts = dge$counts %>% head(-5)
  
  high_quality = edgeR::filterByExpr(dge, min.count=10)
  dge = dge[ high_quality , , keep.lib.sizes=FALSE]
  dge = edgeR::calcNormFactors(dge)
  
  design.matrix = model.matrix(~ droplevels(cluster.samples[["group"]]))
  print(design.matrix)
  dge <- edgeR::estimateDisp(dge, design.matrix)
  
  fit = edgeR::glmFit(dge, design.matrix)
  lrt = edgeR::glmLRT(fit, coef = 2)
  lrt$table$ctrl.logCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 0] %>%
    rowMeans() %>% as.vector()
  lrt$table$cKO.logCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 1] %>%
    rowMeans() %>% as.vector()
  
  final.table = as.data.frame(edgeR::topTags(lrt, n=nrow(dge$counts)))
  final.table$gene_name = rownames(final.table)
  write.csv(final.table, file=paste0('figures/pseudobulk_de/cluster_lump_',cluster,'.csv'))
  
  kwanlibr::make_volcano(
    lrt,
    figure_title = paste0('Cluster Lump ', cluster,
                          '\nFoxp1 cKO vs Control'),
    filename = paste0('cluster_lump_',cluster),
    figure_dir = 'figures/pseudobulk_de/',
    fdr = 0.05)
  
  lrt
})

