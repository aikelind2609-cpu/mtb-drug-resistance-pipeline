
log <- file(snakemake@log[[1]], open="wt")
sink(log); sink(log, type="message")

library(DESeq2)
library(ggplot2)
library(pheatmap)

counts_file <- snakemake@input[["counts"]]
meta_file   <- snakemake@input[["metadata"]]
padj_cutoff <- snakemake@params[["padj"]]
lfc_cutoff  <- snakemake@params[["lfc"]]
ref_cond    <- snakemake@params[["ref"]]

counts_raw <- read.csv(counts_file, row.names=1, check.names=FALSE)
meta       <- read.csv(meta_file,   row.names=1)

message("Count matrix: ", nrow(counts_raw), " genes x ", ncol(counts_raw), " samples")
message("Count columns: ", paste(colnames(counts_raw)[1:3], collapse=", "))
message("Meta rownames: ", paste(rownames(meta)[1:3],       collapse=", "))

common <- intersect(rownames(meta), colnames(counts_raw))
message("Common samples: ", length(common))

counts <- round(as.matrix(counts_raw[, common, drop=FALSE]))
counts[counts < 0] <- 0
meta   <- meta[common, , drop=FALSE]

message("Genes before filter: ", nrow(counts))

meta$condition <- factor(meta$condition, levels=c(ref_cond, "treated"))

dds  <- DESeqDataSetFromMatrix(countData=counts, colData=meta, design=~condition)
keep <- rowSums(counts(dds) >= 5) >= 3
dds  <- dds[keep, ]
message("Genes after filter: ", sum(keep))

dds <- DESeq(dds)
res <- results(dds, contrast=c("condition","treated",ref_cond), alpha=padj_cutoff)
summary(res)

res_df         <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df$sig     <- with(res_df,
  ifelse(!is.na(padj) & padj < padj_cutoff & log2FoldChange >  lfc_cutoff, "up",
  ifelse(!is.na(padj) & padj < padj_cutoff & log2FoldChange < -lfc_cutoff, "down", "not_sig")))

write.csv(res_df, snakemake@output[["degs"]], row.names=FALSE)
message("Up: ",   sum(res_df$sig=="up",   na.rm=TRUE))
message("Down: ", sum(res_df$sig=="down", na.rm=TRUE))

vst_mat <- assay(vst(dds, blind=FALSE))
write.csv(vst_mat, snakemake@output[["norm_counts"]])

p_vol <- ggplot(res_df[!is.na(res_df$padj),],
                aes(log2FoldChange, -log10(padj), color=sig)) +
  geom_point(alpha=0.5, size=0.9) +
  scale_color_manual(values=c("up"="#C0392B","down"="#1C5068","not_sig"="grey70")) +
  geom_vline(xintercept=c(-lfc_cutoff, lfc_cutoff), linetype="dashed") +
  geom_hline(yintercept=-log10(padj_cutoff), linetype="dashed") +
  theme_bw(base_size=12) +
  labs(title="M. tuberculosis H37Rv: drug-treated vs control",
       x="log2 fold change", y="-log10 adjusted p-value")
ggsave(snakemake@output[["volcano"]], p_vol, width=8, height=6)

pca_data <- plotPCA(vst(dds, blind=FALSE), intgroup="condition", returnData=TRUE)
p_pca <- ggplot(pca_data, aes(PC1, PC2, color=condition)) +
  geom_point(size=3) + theme_bw(base_size=12) +
  labs(title="PCA of VST-normalized counts")
ggsave(snakemake@output[["pca"]], p_pca, width=7, height=5)

top50 <- head(res_df[order(res_df$padj, na.last=TRUE), "gene_id"], 50)
top50 <- top50[top50 %in% rownames(vst_mat)]
if (length(top50) > 1) {
  mat <- vst_mat[top50, ]
  mat <- mat - rowMeans(mat)
  ann <- data.frame(condition=meta$condition, row.names=colnames(mat))
  pdf(snakemake@output[["heatmap"]], width=10, height=9)
  pheatmap(mat, annotation_col=ann, show_colnames=FALSE,
           color=colorRampPalette(c("#1C5068","white","#C0392B"))(100),
           main="Top 50 DEGs")
  dev.off()
} else {
  pdf(snakemake@output[["heatmap"]])
  plot.new(); text(0.5,0.5,"Not enough DEGs")
  dev.off()
}

sink(); sink(type="message")
