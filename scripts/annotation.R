library(org.Hs.eg.db)
library(AnnotationDbi)

df <- read.delim("results/genes.tsv")

ids <- sub("\\..*$", "", df$gene)

df$SYMBOL <- mapIds(
  org.Hs.eg.db,
  keys = ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "asNA"
)

df$GENENAME <- mapIds(
  org.Hs.eg.db,
  keys = ids,
  column = "GENENAME",
  keytype = "ENSEMBL",
  multiVals = "asNA"
)

df$ENTREZID <- mapIds(
  org.Hs.eg.db,
  keys = ids,
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "asNA"
)

df <- df[order(df$padj), ]

deg <- subset(
  df,
  !is.na(padj) &
  padj < 0.05 &
  abs(log2FoldChange) >= 1
)

up <- subset(deg, log2FoldChange >= 1)

down <- subset(deg, log2FoldChange <= -1)

write.csv(df,
          "results/annotated_all_genes.csv",
          row.names = FALSE)

write.csv(deg,
          "results/annotated_DEGs.csv",
          row.names = FALSE)

write.csv(up,
          "results/upregulated.csv",
          row.names = FALSE)

write.csv(down,
          "results/downregulated.csv",
          row.names = FALSE)

write.csv(head(deg, 50),
          "results/annotated_top50.csv",
          row.names = FALSE)

cat("\n===== ANNOTATION SUMMARY =====\n")

cat("Total genes:", nrow(df), "\n")
cat("Mapped symbols:", sum(!is.na(df$SYMBOL)), "\n")
cat("Unmapped or ambiguous:",
    sum(is.na(df$SYMBOL)), "\n")

cat("Mapping percentage:",
    round(mean(!is.na(df$SYMBOL)) * 100, 2),
    "%\n")

cat("Total DEGs:", nrow(deg), "\n")
cat("Upregulated:", nrow(up), "\n")
cat("Downregulated:", nrow(down), "\n")

cat("\n===== TOP 20 GENES =====\n")

print(head(deg[, c(
  "SYMBOL",
  "GENENAME",
  "log2FoldChange",
  "padj"
)], 20))
