#Transcriptome differential analysis and visualization 
#Load R packages
library(tidyverse)
library(pheatmap)
library(clusterProfiler)
library(org.Mm.eg.db)
library(fgsea)
library(ggplot2)
library(VennDiagram)
library(grid)
library(data.table)

#Read data
expr_df <- read.csv("data_demo.csv", row.names = 1, check.names = FALSE)
group_df <- read.csv("group_demo.csv", row.names = 1)

expr_df <- expr_df[, rownames(group_df)]

##################Transcriptome differential analysis
group_vec <- group_df$group
control_group <- "C57"
treat_group <- "PRDM"

control_idx <- which(group_vec == control_group)
treat_idx <- which(group_vec == treat_group)

fc <- rowMeans(expr_df[, treat_idx]) / rowMeans(expr_df[, control_idx])
log2fc <- log2(fc)

p_vals <- apply(expr_df, 1, function(gene_expr) {
  t.test(gene_expr[treat_idx], gene_expr[control_idx])$p.value
})
padj <- p.adjust(p_vals, method = "fdr")

volcano_df <- data.frame(
  gene = rownames(expr_df),
  log2fc = log2fc,
  padj = padj
) %>%
  mutate(
    sig = case_when(
      padj < 0.05 & abs(log2fc) >= 1 ~ "Significant",
      padj < 0.05 & abs(log2fc) < 1 ~ "p<0.05",
      TRUE ~ "Not significant"
    ),
    sig = factor(sig, levels = c("Not significant", "p<0.05", "Significant"))
  )

#Intersection analysis
real_up_genes <- volcano_df$gene[volcano_df$padj < 0.05 & volcano_df$log2fc > 1] 
real_down_genes <- volcano_df$gene[volcano_df$padj < 0.05 & volcano_df$log2fc < -1] 

draw_universal_venn(
  gene_sets = list(Up = real_up_genes, Down = real_down_genes),
  plot_title = "Differential Genes (Up vs Down)"
)

#volcano plot
ggplot(volcano_df, aes(x = log2fc, y = -log10(padj), color = sig)) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
  scale_color_manual(values = c("black", "green", "red")) +
  labs(x = "log2(Fold Change)", y = "-log10(Adjusted p-value)", color = "Status") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12)
  )
ggsave("volcano_plot.pdf", width = 6, height = 5)


##################Analysis of key gene expression levels
# Screening for DEGs（padj<0.05 & |log2fc|>1）
sig_genes <- volcano_df %>% filter(sig == "Significant") %>% pull(gene)
sig_expr <- expr_df[sig_genes, ]
z_score_expr <- t(scale(t(sig_expr)))

# Heat map
pheatmap(
  z_score_expr,
  annotation_col = group_df,
  show_rownames = FALSE,
  scale = "row",
  color = colorRampPalette(c("blue", "white", "red"))(100),
  treeheight_row = 20,
  treeheight_col = 20,
  fontsize = 10,
  filename = "heatmap.pdf",
  width = 10,
  height = 8
)


##################Functional enrichment analysis
sig_entrez <- mapIds(
  org.Mm.eg.db,
  keys = sig_genes,
  keytype = "ENSEMBL"
)
sig_entrez <- na.omit(sig_entrez)

enrich <- enrich(
  gene = sig_entrez,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "ALL",
  pAdjustMethod = "fdr",
  qvalueCutoff = 0.05
)

#Bubble plot
go_bubble <- dotplot(
  go_enrich,
  showCategory = 8,
  split = "ONTOLOGY",
  x = "GeneRatio",
  color = "p.adjust",
  size = "Count"
) +
  facet_grid(ONTOLOGY ~ ., scales = "free") +
  scale_color_gradient(low = "blue", high = "red") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("GO_enrichment_bubble.pdf", go_bubble, width = 10, height = 12)

#Bar plot
go_plot <- dotplot(go_enrich, showCategory = 15, split = "ONTOLOGY") +
  facet_grid(ONTOLOGY~., scale = "free") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("GO_enrichment.pdf", go_plot, width = 12, height = 8)

go_bar <- barplot(go_enrich, showCategory = 20)
ggsave("GO_barplot.pdf", go_bar, width = 10, height = 8)



##################GSEA analysis
#Construct a list of sorted genes
ranked_genes <- volcano_df %>%
  filter(!is.na(padj) & !is.infinite(log2fc)) %>%
  mutate(rank_score = log2fc * (-log10(padj))) %>%
  arrange(desc(rank_score)) %>%
  pull(rank_score, name = gene)


go_terms <- keys(org.Mm.eg.db, keytype = "GO")
go2gene <- select(org.Mm.eg.db, keys = go_terms, columns = "SYMBOL", keytype = "GO")
go2name <- select(org.Mm.eg.db, keys = go_terms, columns = "GONAME", keytype = "GO")

go_gene_sets <- split(go2gene$SYMBOL, go2gene$GO)
go_gene_sets <- go_gene_sets[sapply(go_gene_sets, length) >= 15 & sapply(go_gene_sets, length) <= 500]

#GSEA analysis
fgsea_res <- fgsea(
  pathways = go_gene_sets,
  stats = ranked_genes,
  minSize = 15,
  maxSize = 500,
  nperm = 1000 
)

sig_gsea <- fgsea_res %>% filter(padj < 0.05) %>% arrange(padj)
sig_gsea$pathway_name <- go2name$GONAME[match(sig_gsea$pathway, go2name$GO)]

for (i in 1:min(3, nrow(sig_gsea))) {
  pathway_id <- sig_gsea$pathway[i]
  pathway_name <- sig_gsea$pathway_name[i]

#GSEA plot
  p <- plotEnrichment(
    pathway = go_gene_sets[[pathway_id]],
    stats = ranked_genes
  ) +
    labs(title = pathway_name) +
    theme_bw()
  
  ggsave(paste0("GSEA_", gsub("/", "_", pathway_name), ".pdf"), p, width = 6, height = 4)
}