
log <- file(snakemake@log[[1]], open="wt")
sink(log); sink(log, type="message")

library(Biostrings)
library(ggplot2)

mtb_file    <- snakemake@input[["mtb_cds"]]
mbovis_file <- snakemake@input[["mbovis_cds"]]
cutoff      <- snakemake@params[["cutoff"]]

mtb_seqs    <- readDNAStringSet(mtb_file)
mbovis_seqs <- readDNAStringSet(mbovis_file)

common <- intersect(names(mtb_seqs), names(mbovis_seqs))
message("Common genes to process: ", length(common))

# Manual Nei-Gojobori dN/dS calculation
calc_dnds <- function(seq1, seq2) {
  len <- min(nchar(seq1), nchar(seq2))
  len <- floor(len/3)*3
  if (len < 30) return(list(dN=NA, dS=NA, dNdS=NA))
  
  s1 <- substr(seq1, 1, len)
  s2 <- substr(seq2, 1, len)
  
  syn_sites <- 0; nonsyn_sites <- 0
  syn_diff  <- 0; nonsyn_diff  <- 0
  
  genetic_code <- c(
    "TTT"="F","TTC"="F","TTA"="L","TTG"="L",
    "CTT"="L","CTC"="L","CTA"="L","CTG"="L",
    "ATT"="I","ATC"="I","ATA"="I","ATG"="M",
    "GTT"="V","GTC"="V","GTA"="V","GTG"="V",
    "TCT"="S","TCC"="S","TCA"="S","TCG"="S",
    "CCT"="P","CCC"="P","CCA"="P","CCG"="P",
    "ACT"="T","ACC"="T","ACA"="T","ACG"="T",
    "GCT"="A","GCC"="A","GCA"="A","GCG"="A",
    "TAT"="Y","TAC"="Y","TAA"="*","TAG"="*",
    "CAT"="H","CAC"="H","CAA"="Q","CAG"="Q",
    "AAT"="N","AAC"="N","AAA"="K","AAG"="K",
    "GAT"="D","GAC"="D","GAA"="E","GAG"="E",
    "TGT"="C","TGC"="C","TGA"="*","TGG"="W",
    "CGT"="R","CGC"="R","CGA"="R","CGG"="R",
    "AGT"="S","AGC"="S","AGA"="R","AGG"="R",
    "GGT"="G","GGC"="G","GGA"="G","GGG"="G"
  )
  
  n_codons <- len %/% 3
  for (i in seq_len(n_codons)) {
    pos   <- (i-1)*3 + 1
    cod1  <- substr(s1, pos, pos+2)
    cod2  <- substr(s2, pos, pos+2)
    if (nchar(cod1) < 3 || nchar(cod2) < 3) next
    if (grepl("N", cod1) || grepl("N", cod2)) next
    aa1 <- genetic_code[cod1]; aa2 <- genetic_code[cod2]
    if (is.na(aa1) || is.na(aa2)) next
    if (aa1 == "*" || aa2 == "*") next
    
    # Count synonymous sites (simplified: 1/3 per codon position)
    syn_sites    <- syn_sites + 1
    nonsyn_sites <- nonsyn_sites + 2
    
    if (cod1 != cod2) {
      if (aa1 == aa2) syn_diff    <- syn_diff + 1
      else            nonsyn_diff <- nonsyn_diff + 1
    }
  }
  
  if (syn_sites == 0 || nonsyn_sites == 0) return(list(dN=NA, dS=NA, dNdS=NA))
  
  pS <- syn_diff    / syn_sites
  pN <- nonsyn_diff / nonsyn_sites
  
  # Jukes-Cantor correction
  dS <- if (pS < 0.75) -0.75 * log(1 - (4/3)*pS) else NA
  dN <- if (pN < 0.75) -0.75 * log(1 - (4/3)*pN) else NA
  
  dNdS <- if (!is.na(dN) && !is.na(dS) && dS > 0) dN/dS else NA
  list(dN=dN, dS=dS, dNdS=dNdS)
}

results <- list()
for (gid in common) {
  seq1 <- as.character(mtb_seqs[[gid]])
  seq2 <- as.character(mbovis_seqs[[gid]])
  
  res  <- calc_dnds(seq1, seq2)
  dnds_val <- res$dNdS
  
  results[[gid]] <- data.frame(
    gene_id   = gid,
    dN        = res$dN,
    dS        = res$dS,
    dNdS      = dnds_val,
    selection = if (is.na(dnds_val))       "undetermined"
                else if (dnds_val > cutoff) "positive"
                else if (dnds_val < 1)      "purifying"
                else                        "neutral",
    stringsAsFactors = FALSE
  )
}

message("Processed: ", length(results))
res_df <- do.call(rbind, results)
message("Positive selection: ", sum(res_df$selection=="positive", na.rm=TRUE))
message("Purifying: ",          sum(res_df$selection=="purifying", na.rm=TRUE))

write.csv(res_df, snakemake@output[["kaks_table"]], row.names=FALSE)

candidates <- res_df[!is.na(res_df$dNdS) & res_df$selection=="positive", ]
write.csv(candidates, snakemake@output[["candidates"]], row.names=FALSE)
message("Candidates written: ", nrow(candidates))

plot_df <- res_df[!is.na(res_df$dNdS), ]
if (nrow(plot_df) > 0) {
  p <- ggplot(plot_df, aes(x=dNdS, fill=selection)) +
    geom_histogram(bins=40, color="white") +
    geom_vline(xintercept=1, linetype="dashed", color="red") +
    scale_fill_manual(values=c("positive"="#C0392B","purifying"="#1C5068",
                               "neutral"="grey60","undetermined"="grey80")) +
    scale_x_log10() +
    theme_bw(base_size=12) +
    labs(title="dN/dS distribution of M. tuberculosis hub genes",
         x="dN/dS (log scale)", y="Number of genes")
  ggsave(snakemake@output[["selection_plot"]], p, width=9, height=5)
} else {
  pdf(snakemake@output[["selection_plot"]])
  plot.new(); text(0.5,0.5,"No dN/dS results")
  dev.off()
}

sink(); sink(type="message")
