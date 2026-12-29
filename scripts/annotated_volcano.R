library(ggplot2)
library(ggrepel)

df <- read.csv("results/annotated_all_genes.csv")

df <- subset(df, !is.na(padj))

df$status <- "Other"

df$status[df$padj < 0.05 &
          df$log2FoldChange >= 1] <- "Upregulated"

df$status[df$padj < 0.05 &
          df$log2FoldChange <= -1] <- "Downregulated"

df$score <- -log10(pmax(df$padj, 1e-300))

df <- df[order(df$padj), ]

up <- subset(df,
             status == "Upregulated" &
             !is.na(SYMBOL))

down <- subset(df,
               status == "Downregulated" &
               !is.na(SYMBOL))

selected <- rbind(
  head(up, 10),
  head(down, 10)
)

p <- ggplot(df,
            aes(log2FoldChange,
                score,
                color = status)) +

  geom_point(alpha = 0.65, size = 1.5) +

  scale_color_manual(values = c(
    "Upregulated" = "#D62839",
    "Downregulated" = "#2563EB",
    "Other" = "#CBD5E1"
  )) +

  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    color = "grey40"
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey40"
  ) +

  geom_text_repel(
    data = selected,
    aes(label = SYMBOL),
    size = 4,
    fontface = "italic",
    color = "black",
    box.padding = 0.6,
    point.padding = 0.4,
    max.overlaps = Inf,
    seed = 42
  ) +

  labs(
    title = "Dexamethasone-Induced Gene Expression",
    subtitle = paste(
      "GSE52778 | Human airway smooth muscle |",
      sum(df$status != "Other"), "DEGs"
    ),
    x = expression(Log[2]~"Fold Change"),
    y = expression(-Log[10]~"Adjusted P-value"),
    color = "Expression",
    caption = "DESeq2 | Adjusted p < 0.05 | Absolute log2FC >= 1"
  ) +

  theme_minimal(base_size = 14) +

  theme(
    plot.title = element_text(
      face = "bold", size = 19
    ),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave("results/annotated_volcano.png",
       p, width = 12, height = 9, dpi = 300)

ggsave("results/annotated_volcano.pdf",
       p, width = 12, height = 9)

print(table(df$status))

print("Annotated volcano plot completed")
