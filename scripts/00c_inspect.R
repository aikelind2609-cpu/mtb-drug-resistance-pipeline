library(GEOquery)

gse <- getGEO("GSE119107", GSEMatrix=TRUE, getGPL=FALSE)

cat("=== Number of datasets ===\n")
cat(length(gse), "\n")

cat("=== Dataset 1 dimensions ===\n")
print(dim(exprs(gse[[1]])))

cat("=== Dataset 1 sample titles ===\n")
print(pData(gse[[1]])$title)

cat("=== Dataset 2 dimensions ===\n")
print(dim(exprs(gse[[2]])))

cat("=== Dataset 2 sample titles ===\n")
print(pData(gse[[2]])$title)

cat("=== Dataset 1 source/condition ===\n")
print(pData(gse[[1]])[, c("title","source_name_ch1")])
