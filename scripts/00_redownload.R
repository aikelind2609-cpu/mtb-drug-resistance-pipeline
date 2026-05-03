
library(GEOquery)

cat("Re-downloading GSE107831 with full expression data...\n")

# Download with GSEMatrix=TRUE gets the processed data
gse <- getGEO("GSE107831", GSEMatrix=TRUE, getGPL=FALSE, AnnotGPL=FALSE)

eset <- gse[[1]]

# Get expression matrix
expr <- exprs(eset)
cat("Expression matrix dimensions:", nrow(expr), "x", ncol(expr), "\n")
cat("First few rownames:", head(rownames(expr), 3), "\n")
cat("First few colnames:", head(colnames(expr), 3), "\n")

if (nrow(expr) == 0) {
  cat("ERROR: Expression matrix is empty\n")
  cat("Trying supplementary file download...\n")
  
  # Try getting supplementary files directly
  getGEOSuppFiles("GSE107831", makeDirectory=FALSE, baseDir="data/counts/")
  cat("Supplementary files downloaded to data/counts/\n")
  cat("Files:\n")
  system("ls -lh data/counts/")
} else {
  # Round to integers for DESeq2
  expr_int <- round(abs(expr))
  write.csv(expr_int, "data/counts/counts_matrix.csv")
  cat("Saved", nrow(expr_int), "genes x", ncol(expr_int), "samples\n")
}
