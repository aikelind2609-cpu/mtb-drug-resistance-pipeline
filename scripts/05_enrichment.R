
log <- file(snakemake@log[[1]], open="wt")
sink(log); sink(log, type="message")

library(clusterProfiler)
library(ggplot2)

candidates <- read.csv(snakemake@input[["candidates"]])
hub_genes  <- read.csv(snakemake@input[["hub_genes"]])
degs       <- read.csv(snakemake@input[["degs"]])

# Triple filtered genes
triple <- Reduce(intersect, list(
  candidates$gene_id,
  hub_genes$gene_id,
  degs$gene_id[!is.na(degs$sig) & degs$sig != "not_sig"]
))
message("Triple-filtered candidates: ", length(triple))

# Background = all hub genes
background <- hub_genes$gene_id
message("Background genes: ", length(background))

# KEGG enrichment with very relaxed thresholds
kegg_res <- tryCatch({
  enrichKEGG(
    gene          = triple,
    universe      = background,
    organism      = "mtu",
    keyType       = "kegg",
    pvalueCutoff  = 1.0,      # show everything
    qvalueCutoff  = 1.0,
    pAdjustMethod = "BH",
    minGSSize     = 1,
    maxGSSize     = 1000
  )
}, error = function(e) {
  message("KEGG error: ", e$message); NULL
})

if (!is.null(kegg_res) && nrow(as.data.frame(kegg_res)) > 0) {
  kegg_df <- as.data.frame(kegg_res)
  message("KEGG pathways found: ", nrow(kegg_df))
  # Mark significant ones
  kegg_df$significant <- kegg_df$pvalue < 0.05
  write.csv(kegg_df, snakemake@output[["kegg_results"]], row.names=FALSE)

  # Plot top 15 by pvalue
  top_kegg <- head(kegg_df[order(kegg_df$pvalue),], 15)
  p <- ggplot(top_kegg, aes(x=reorder(Description, -pvalue),
                             y=-log10(pvalue), fill=pvalue < 0.05)) +
    geom_bar(stat="identity") +
    scale_fill_manual(values=c("TRUE"="#C0392B","FALSE"="#95A5A6"),
                      labels=c("TRUE"="p<0.05","FALSE"="p>=0.05")) +
    coord_flip() +
    theme_bw(base_size=11) +
    labs(title="KEGG pathways — positively selected hub genes",
         x="", y="-log10(p-value)", fill="Significance")
  ggsave(snakemake@output[["kegg_plot"]], p, width=11, height=7)
} else {
  message("No KEGG results at all")
  write.csv(data.frame(), snakemake@output[["kegg_results"]], row.names=FALSE)
  pdf(snakemake@output[["kegg_plot"]])
  plot.new(); text(0.5,0.5,"No KEGG pathways found")
  dev.off()
}

# GO enrichment — use enrichKEGG as proxy since no Mtb OrgDb
go_res <- tryCatch({
  enrichKEGG(
    gene          = triple,
    universe      = background,
    organism      = "mtu",
    keyType       = "kegg",
    pvalueCutoff  = 1.0,
    qvalueCutoff  = 1.0,
    pAdjustMethod = "none",
    minGSSize     = 1
  )
}, error = function(e) { message("GO error: ", e$message); NULL })

if (!is.null(go_res) && nrow(as.data.frame(go_res)) > 0) {
  go_df <- as.data.frame(go_res)
  write.csv(go_df, snakemake@output[["go_results"]], row.names=FALSE)
  p_go <- ggplot(head(go_df[order(go_df$pvalue),],15),
                 aes(x=reorder(Description,-pvalue), y=-log10(pvalue))) +
    geom_bar(stat="identity", fill="#1C5068") +
    coord_flip() + theme_bw(base_size=11) +
    labs(title="Pathway enrichment", x="", y="-log10(p-value)")
  ggsave(snakemake@output[["go_plot"]], p_go, width=11, height=7)
} else {
  write.csv(data.frame(), snakemake@output[["go_results"]], row.names=FALSE)
  pdf(snakemake@output[["go_plot"]])
  plot.new(); text(0.5,0.5,"No pathways found")
  dev.off()
}

sink(); sink(type="message")
