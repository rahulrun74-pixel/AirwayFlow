library(DESeq2)
library(airway)
library(ggplot2)

data(airway)

top50 <- read.csv("results/annotated_top50.csv")

dds <- DESeqDataSet(
  airway,
  design = ~ cell + dex
)

dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]

vsd <- varianceStabilizingTransformation(
  dds, blind = TRUE
)

mat <- assay(vsd)[top50$gene, ]

labels <- ifelse(
  is.na(top50$SYMBOL) | top50$SYMBOL == "",
  top50$gene,
  top50$SYMBOL
)

rownames(mat) <- make.unique(labels)

mat <- t(scale(t(mat)))

stopifnot(all(is.finite(mat)))

mat <- mat[hclust(dist(mat))$order, ]

colnames(mat) <- paste(
  airway$cell,
  airway$dex,
  sep = "_"
)

df <- as.data.frame(as.table(mat))

colnames(df) <- c("Gene", "Sample", "Zscore")

p <- ggplot(df, aes(Sample, Gene, fill = Zscore)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0
  ) +
  labs(
    title = "Top 50 Differentially Expressed Genes",
    subtitle = "Dexamethasone response | GSE52778",
    x = "Samples",
    y = "Gene symbol",
    fill = "Z-score"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 45, hjust = 1
    ),
    axis.text.y = element_text(
      size = 10, face = "italic"
    ),
    plot.title = element_text(
      face = "bold", size = 17
    ),
    panel.grid = element_blank()
  )

ggsave("results/annotated_heatmap.png",
       p, width = 10, height = 14, dpi = 300)

ggsave("results/annotated_heatmap.pdf",
       p, width = 10, height = 14)

print("Annotated heatmap completed")
