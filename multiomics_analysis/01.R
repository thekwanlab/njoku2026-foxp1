setwd('/nfs/turbo/umms-kykwan/projects/foxp1_seq/multiomics_analysis/')

librarian::shelf(
  dplyr,
  ggplot2,
  ggExtra,
  latex2exp
)

FDR_THRESHOLD = 0.05

bulk.DE = read.csv('../bulk_rna_seq_p7/tables/nex.csv') %>%
  distinct(gene_name, .keep_all = TRUE) %>%
  filter(FDR < FDR_THRESHOLD)
down.bulk.DE = bulk.DE %>%
  filter(logFC < 0)
up.bulk.DE = bulk.DE %>%
  filter(logFC > 0)

paste('Up DE genes   :', dim(up.bulk.DE)[1])
paste('Down DE genes :', dim(down.bulk.DE)[1])

nochange.tibble = readxl::read_xlsx('files/nex_groupCPM_longer.xlsx')
nochange.genes.low = nochange.tibble[[3]] %>% purrr::discard(is.na)
nochange.genes.high = nochange.tibble[[4]] %>% purrr::discard(is.na)

tss.regions = read.table('/nfs/turbo/umms-kykwan/projects/reference/tss/TSS.bed') %>%
  purrr::set_names(c('Chr','Start','End','gene_name','dot','strand')) %>%
  filter(Chr != 'chrM')

join_tss = function(df) {
  joined = df %>%
    inner_join(tss.regions, by='gene_name') %>%
    select(Chr,Start,End,gene_name,dot,strand)
    # add_row(Chr='chr1', Start=301, End=302, gene_name='test', dot='.', strand='+')
  return(joined)
}

down.gene.tss = down.bulk.DE %>% join_tss()
up.gene.tss = up.bulk.DE %>% join_tss()
nochange.low.gene.tss = data.frame(gene_name = nochange.genes.low) %>% join_tss()
nochange.high.gene.tss = data.frame(gene_name = nochange.genes.high) %>% join_tss()

write.table(down.gene.tss, file='files/down_gene_tss.bed',
            sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(up.gene.tss, file='files/up_gene_tss.bed',
            sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(nochange.low.gene.tss, file='files/nochange_low_gene_tss.bed',
            sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(nochange.high.gene.tss, file='files/nochange_high_gene_tss.bed',
            sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)

# system('./02_binding_profiles.sh')

quartiles = c('Q1','Q2','Q3','Q4')
quartile.gene.lists = readxl::read_xlsx('files/nex_groupCPM_intersections.xlsx')
for (i in 1:4) {
  quartile = quartiles[i]
  gene.list = quartile.gene.lists[[4-i+1]] %>% purrr::discard(is.na) %>% unique()
  quartile.df = data.frame(gene_name = gene.list) %>% join_tss()
  write.table(quartile.df, file=paste0('files/',quartile,'_wt_expr_tss.bed'),
              sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
}
