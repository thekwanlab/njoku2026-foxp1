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

for (cre.line in c('nex','emx')) {
  
  cre.samples = kwanlibr::subset_samples(samples, 'treatment', cre.line, 'CTRL')
  cre.sample.table = cre.samples %>% 
    select(Sample_ID, filepath, treatment) %>%
    rename(sampleName = Sample_ID, files = filepath, condition = treatment)
  dge = edgeR::readDGE(cre.sample.table)
  dge$counts = dge$counts %>% head(-5)
  dge.merged.genes = dge$counts %>% merge(gtf,  by.x = "row.names", by.y = "gene_id")
  colnames(dge.merged.genes)[1] = 'gene_id'
  dge$genes = dge.merged.genes[,c('gene_id','gene_name','gene_type')]
  remove(dge.merged.genes)
  dge = calcNormFactors(dge)
  
  design.matrix = model.matrix(~ droplevels(cre.sample.table[["condition"]]))
  dge <- edgeR::estimateDisp(dge, design.matrix)
  
  dge$CTRL.AveLogCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 0] %>% 
    rowMeans() %>% as.vector()
  dge$cre.AveLogCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 1] %>% 
    rowMeans() %>% as.vector()
  browser()
  
  fit <- edgeR::glmFit(dge, design.matrix)
  lrt <- edgeR::glmLRT(fit, coef=2)
  
  lrt$table$CTRL.logCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 0] %>% 
    rowMeans() %>% as.vector()
  lrt$table$cre.logCPM = cpm(dge, log=TRUE)[,dge$design[,2] == 1] %>% 
    rowMeans() %>% as.vector()
  
  final.table = as.data.frame(edgeR::topTags(lrt, n = nrow(dge$counts)))
  write.csv(final.table, file=paste0('tables/',cre.line, '_groupCPM.csv'))
}
