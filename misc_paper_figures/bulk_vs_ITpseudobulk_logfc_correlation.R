setwd('/nfs/turbo/umms-kykwan/projects/foxp1_seq/misc_paper_figures')

librarian::shelf(
    kwanlibr,
    ggplot2,
    dplyr,
    DescTools
)

FDR_THRESHOLD = 0.01

# load bulk DE results, keep significant genes only
bulk_DE_df = read.csv('../bulk_rna_seq_p7/tables/nex.csv') %>%
    select(gene_name, logFC, FDR) %>%
    distinct(gene_name, .keep_all=TRUE) %>%
    filter(FDR < FDR_THRESHOLD)

# load IT pseudobulk DE results
IT_DE_df = read.csv('../single_cell_multiome/analysis/bonsai_clustering/figures/pseudobulk_de/cluster_lump_all_IT.csv') %>%
    select(gene_name, logFC, FDR) %>%
    distinct(gene_name, .keep_all=TRUE)

# left join bulk onto IT; drop genes with no IT pseudobulk result
joined.de = bulk_DE_df %>%
    left_join(IT_DE_df, by='gene_name', suffix=c('.bulk','.IT')) %>%
    filter(!is.na(logFC.IT), !is.na(logFC.bulk))

n.genes = nrow(joined.de)
n.missing = nrow(bulk_DE_df) - n.genes
message(n.missing, ' bulk DE genes not found in IT pseudobulk results (excluded)')

ccc = DescTools::CCC(joined.de[['logFC.IT']], joined.de[['logFC.bulk']])$rho.c$est

# symmetric axis limits so the y = x line is meaningful
axis.lim = ceiling(max(abs(c(joined.de$logFC.IT, joined.de$logFC.bulk))))

ccc.plot = joined.de %>%
    mutate(direction = case_when(
        is.na(FDR.IT) | FDR.IT > FDR_THRESHOLD ~ "ns in IT",
        logFC.IT > 0 & logFC.bulk > 0 ~ "upreg",
        logFC.IT < 0 & logFC.bulk < 0 ~ "downreg",
        TRUE ~ "discordant"
    )) %>%
    # draw grey first, discordant last so they sit on top
    arrange(factor(direction, levels=c('ns in IT','upreg','downreg','discordant'))) %>%
    ggplot(aes(x=logFC.IT, y=logFC.bulk)) +
    theme_minimal() +
    geom_point(aes(color=direction)) +
    scale_color_manual(values = c(`ns in IT` = "grey",
                                  upreg = kwanlibr::VOLCANO_RED,
                                  downreg = kwanlibr::VOLCANO_BLUE,
                                  discordant = "black")) +
    geom_abline(slope=1, color='grey', linetype='dashed') +
    labs(title = paste0('logFC: bulk (Nex-cre P7) vs IT pseudobulk',
                        '\n', n.genes, ' bulk DE genes with <', FDR_THRESHOLD, ' FDR'),
         x = 'IT pseudobulk logFC',
         y = 'bulk RNA-seq logFC') +
    annotate('text', x=axis.lim/2, y=-axis.lim*2/3,
             label=paste0('CCC = ', round(ccc, 3)),
             color = "black", size = 5) +
    coord_fixed(xlim = c(-axis.lim, axis.lim), ylim = c(-axis.lim, axis.lim))
ccc.plot

kwanlibr::ggsave_vector_raster(
    'figures/bulk_vs_ITpseudobulk_logfc_correlation/bulk_vs_ITpseudobulk_logfc_correlation',
    width=6, height=5,
    plot=ccc.plot
)
