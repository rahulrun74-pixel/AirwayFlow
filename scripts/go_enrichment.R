library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

dir.create("results/GO", showWarnings = FALSE)

df <- read.csv("results/annotated_all_genes.csv")

df <- subset(df, !is.na(padj))

df$gene <- sub("\\..*$", "", df$gene)

# Background genes eligible for DEG selection
background <- unique(df$gene)

# Upregulated genes
up <- unique(df$gene[
  df$padj < 0.05 &
  df$log2FoldChange >= 1
])

# Downregulated genes
down <- unique(df$gene[
  df$padj < 0.05 &
  df$log2FoldChange <= -1
])

cat("Background genes:", length(background), "\n")
cat("Upregulated:", length(up), "\n")
cat("Downregulated:", length(down), "\n")

run_go <- function(genes, direction, ontology) {

  cat("\nRunning:", direction, ontology, "\n")

  ego <- enrichGO(
    gene = genes,
    universe = background,
    OrgDb = org.Hs.eg.db,
    keyType = "ENSEMBL",
    ont = ontology,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = 10,
    maxGSSize = 500,
    readable = TRUE
  )

  prefix <- paste0(
    "results/GO/",
    direction, "_", ontology
  )

  if (is.null(ego)) {
    cat("No testable terms found\n")
    return(invisible(NULL))
  }

  all_terms <- ego@result

  write.csv(
    all_terms,
    paste0(prefix, "_all.csv"),
    row.names = FALSE
  )

  significant <- subset(
    all_terms,
    !is.na(p.adjust) & p.adjust < 0.05
  )

  significant <- significant[
    order(significant$p.adjust), ]

  write.csv(
    significant,
    paste0(prefix, "_significant.csv"),
    row.names = FALSE
  )

  cat("Significant GO terms:",
      nrow(significant), "\n")

  if (nrow(significant) == 0) {
    return(invisible(NULL))
  }

  print(head(
    significant[, c(
      "Description",
      "Count",
      "p.adjust"
    )], 10
  ))

  top <- head(significant, 15)

  top$Ratio <- vapply(
    strsplit(top$GeneRatio, "/"),
    function(x) as.numeric(x[1]) /
                as.numeric(x[2]),
    numeric(1)
  )

  top$Description <- factor(
    top$Description,
    levels = rev(unique(top$Description))
  )

  p <- ggplot(
    top,
    aes(
      x = Ratio,
      y = Description,
      size = Count,
      color = -log10(pmax(p.adjust, 1e-300))
    )
  ) +
    geom_point(alpha = 0.9) +
    scale_color_gradient(
      low = "#2563EB",
      high = "#DC2626"
    ) +
    scale_size(range = c(3, 9)) +
    scale_y_discrete(
      labels = function(x)
        vapply(x, function(s)
          paste(strwrap(s, 45), collapse = "\n"),
          character(1))
    ) +
    labs(
      title = paste(
        direction, "Genes - GO", ontology
      ),
      subtitle = "GSE52778 | Dexamethasone response",
      x = "Gene ratio",
      y = NULL,
      color = "-log10(FDR)",
      size = "Gene count"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(
        face = "bold", size = 17
      )
    )

  ggsave(
    paste0(prefix, ".png"),
    p, width = 13, height = 10, dpi = 300
  )

  ggsave(
    paste0(prefix, ".pdf"),
    p, width = 13, height = 10
  )

  saveRDS(ego, paste0(prefix, ".rds"))
}

for (ontology in c("BP", "MF", "CC")) {

  run_go(up, "Upregulated", ontology)

  run_go(down, "Downregulated", ontology)
}

capture.output(
  sessionInfo(),
  file = "results/GO/session.txt"
)

cat("\nGO enrichment completed successfully\n")
