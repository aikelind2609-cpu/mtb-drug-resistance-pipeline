
log <- file(snakemake@log[[1]], open="wt")
sink(log); sink(log, type="message")

library(WGCNA)
options(stringsAsFactors=FALSE)
allowWGCNAThreads(snakemake@threads)

norm_counts <- read.csv(snakemake@input[["norm_counts"]], row.names=1)
meta        <- read.csv(snakemake@input[["metadata"]],    row.names=1)
top_n       <- snakemake@params[["top_n"]]
soft_power  <- snakemake@params[["soft_power"]]
merge_h     <- snakemake@params[["merge_h"]]
min_mod     <- snakemake@params[["min_mod"]]

expr <- t(norm_counts)
vars <- apply(expr, 2, var)
expr <- expr[, order(vars, decreasing=TRUE)[1:min(top_n, ncol(expr))]]
message("Genes for WGCNA: ", ncol(expr))

gsg <- goodSamplesGenes(expr, verbose=0)
if (!gsg$allOK) expr <- expr[gsg$goodSamples, gsg$goodGenes]

# Fix soft power: pick lowest power where R^2 > 0.85 AND slope is negative
if (soft_power == 0) {
  sft <- pickSoftThreshold(expr, powerVector=1:20, networkType="unsigned", verbose=0)
  fit <- sft$fitIndices
  # Must have negative slope (col 3) and R^2 > 0.85
  ok  <- fit[fit[,3] < 0 & fit[,2] > 0.85, 1]
  soft_power <- if (length(ok) > 0) min(ok) else 12
  message("Auto soft power chosen: ", soft_power)
}

net <- blockwiseModules(
  expr,
  power             = soft_power,
  TOMType           = "unsigned",
  minModuleSize     = min_mod,
  mergeCutHeight    = merge_h,
  numericLabels     = FALSE,
  pamRespectsDendro = FALSE,
  saveTOMs          = FALSE,
  verbose           = 0
)
message("Modules found: ", length(unique(net$colors)) - 1)

module_df <- data.frame(gene_id=names(net$colors), module=net$colors)
write.csv(module_df, snakemake@output[["modules"]], row.names=FALSE)

# Match metadata to expression samples
meta_ordered <- meta[rownames(expr), , drop=FALSE]
trait <- as.numeric(meta_ordered$condition == "treated")
names(trait) <- rownames(meta_ordered)

MEs     <- net$MEs
trait_v <- trait[rownames(MEs)]
mt_cor  <- cor(MEs, trait_v, use="p")
mt_pval <- corPvalueStudent(mt_cor, nrow(MEs))

message("Module-trait correlations computed: ", nrow(mt_cor))
message("Any NA in correlations: ", any(is.na(mt_cor)))

# Replace NA with 0 for heatmap
mt_cor_plot  <- mt_cor
mt_pval_plot <- mt_pval
mt_cor_plot[is.na(mt_cor_plot)]   <- 0
mt_pval_plot[is.na(mt_pval_plot)] <- 1

pdf(snakemake@output[["heatmap"]], width=6, height=10)
tryCatch({
  labeledHeatmap(
    Matrix      = mt_cor_plot,
    xLabels     = "Drug treatment",
    yLabels     = rownames(mt_cor_plot),
    colorLabels = FALSE,
    colors      = blueWhiteRed(50),
    textMatrix  = paste0(round(mt_cor_plot,2), "\n(p=", signif(mt_pval_plot,1), ")"),
    setStdMargins = FALSE,
    cex.text    = 0.7,
    main        = "Module-trait correlation"
  )
}, error=function(e) {
  message("Heatmap error: ", e$message)
  plot.new()
  text(0.5, 0.5, paste("Heatmap error:", e$message))
})
dev.off()

# Dendrogram
pdf(snakemake@output[["dendro"]], width=12, height=6)
plotDendroAndColors(net$dendrograms[[1]], net$colors[net$blockGenes[[1]]],
                    "Module", dendroLabels=FALSE, addGuide=TRUE,
                    main="Gene dendrogram and module colours")
dev.off()

# Hub genes from significant modules
sig_mods <- rownames(mt_cor)[!is.na(mt_cor) & abs(mt_cor) > 0.3]
sig_mods <- gsub("^ME","", sig_mods)
message("Significant modules: ", paste(sig_mods, collapse=", "))

# If no significant modules, use all non-grey modules
if (length(sig_mods) == 0) {
  sig_mods <- unique(net$colors[net$colors != "grey"])
  message("No significant modules — using all: ", paste(sig_mods, collapse=", "))
}

hub_list <- lapply(sig_mods, function(mod) {
  genes    <- names(net$colors[net$colors == mod])
  if (length(genes) < 2) return(NULL)
  mod_expr <- expr[, genes, drop=FALSE]
  ME       <- MEs[, paste0("ME", mod)]
  kme      <- cor(mod_expr, ME, use="p")
  data.frame(
    gene_id  = rownames(kme),
    module   = mod,
    kME      = kme[,1]
  )
})
hub_df <- do.call(rbind, Filter(Negate(is.null), hub_list))
hub_df <- hub_df[!is.na(hub_df$kME) & hub_df$kME > 0.7, ]
message("Hub genes: ", nrow(hub_df))

# If still empty, take top 50 by kME from any module
if (nrow(hub_df) == 0) {
  message("Relaxing kME threshold to 0.5")
  hub_list2 <- lapply(sig_mods, function(mod) {
    genes <- names(net$colors[net$colors == mod])
    if (length(genes) < 2) return(NULL)
    mod_expr <- expr[, genes, drop=FALSE]
    ME <- MEs[, paste0("ME", mod)]
    kme <- cor(mod_expr, ME, use="p")
    data.frame(gene_id=rownames(kme), module=mod, kME=kme[,1])
  })
  hub_df <- do.call(rbind, Filter(Negate(is.null), hub_list2))
  hub_df <- hub_df[!is.na(hub_df$kME), ]
  hub_df <- head(hub_df[order(-abs(hub_df$kME)), ], 100)
}

write.csv(hub_df, snakemake@output[["hub_genes"]], row.names=FALSE)
message("Final hub genes written: ", nrow(hub_df))

# Network plot
pdf(snakemake@output[["network_pdf"]], width=10, height=8)
tryCatch({
  top_mod   <- sig_mods[1]
  top_genes <- names(net$colors[net$colors == top_mod])[1:min(30, sum(net$colors==top_mod))]
  TOM_sub   <- TOMsimilarityFromExpr(expr[, top_genes], power=soft_power)
  plotDendroAndColors(
    hclust(as.dist(1-TOM_sub), method="average"),
    net$colors[top_genes],
    main=paste("Top module:", top_mod)
  )
}, error=function(e) {
  plot.new(); text(0.5,0.5,paste("Network plot error:", e$message))
})
dev.off()

sink(); sink(type="message")
