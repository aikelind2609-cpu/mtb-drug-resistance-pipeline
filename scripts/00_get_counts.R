library(GEOquery)

cat("Downloading GSE107831...\n")
gse <- getGEO("GSE107831", GSEMatrix=TRUE, getGPL=FALSE)

eset  <- gse[[1]]
counts <- exprs(eset)
meta   <- pData(eset)

cat("Dimensions:", nrow(counts), "genes x", ncol(counts), "samples\n")
cat("\n=== SAMPLE TITLES ===\n")
print(meta$title)
cat("\n=== SOURCE ===\n")
print(meta$source_name_ch1)

write.csv(counts, "data/counts/counts_matrix.csv")
write.csv(meta,   "data/raw/metadata_raw.csv")
cat("\nDone.\n")
