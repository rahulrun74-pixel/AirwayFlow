library(clusterProfiler)
library(ggplot2)
library(org.Hs.eg.db)

options(timeout = 300)

dir.create("results/KEGG", showWarnings = FALSE)

df <- read.csv(
  "results/annotated_all_genes.csv",
  colClasses = c(ENTREZID = "character")
)

df <- subset(
  df,
  !is.na(padj) &
  !is.na(ENTREZID) &
  ENTREZID != ""
)

background <- unique(df$ENTREZID)

up <- unique(df$ENTREZID[
  df$padj < 0.05 &
  df$log2FoldChange >= 1
])

down <- unique(df$ENTREZID[
  df$padj < 0.05 &
  df$log2FoldChange <= -1
])

cat("Mapped background:", length(background), "\n")
cat("Mapped upregulated:", length(up), "\n")
cat("Mapped downregulated:", length(down), "\n")

run_kegg <- function(genes, direction) {

  cat("\nRunning KEGG:", direction, "\n")

  ek <- enrichKEGG(
    gene = genes,
    universe = background,
    organism = "hsa",
    keyType = "kegg",
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    qvalueCutoff = 1,
    minGSSize = 10,
    maxGSSize = 500
  )

  if (is.null(ek)) {
    cat("No testable pathways found\n")
    return(invisible(NULL))
  }

  prefix <- paste0(
    "results/KEGG/",
    direction, "_KEGG"
  )

  saveRDS(ek, paste0(prefix, ".rds"))

  all_results <- ek@result

  write.csv(
    all_results,
    paste0(prefix, "_all.csv"),
    row.names = FALSE
  )

  sig <- subset(
    all_results,
    !is.na(p.adjust) & p.adjust < 0.05
  )

  sig <- sig[order(sig$p.adjust), ]

  write.csv(
    sig,
    paste0(prefix, "_significant.csv"),
    row.names = FALSE
  )

  cat("Significant pathways:", nrow(sig), "\n")

  if (nrow(sig) == 0) {
    cat("No pathways passed FDR < 0.05\n")
    return(invisible(NULL))
  }

  print(head(sig[, c(
    "ID",
    "Description",
    "Count",
    "p.adjust"
  )], 15))

  top <- head(sig, 15)

  top$Ratio <- vapply(
    strsplit(top$GeneRatio, "/"),
    function(x)
      as.numeric(x[1]) / as.numeric(x[2]),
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

    scale_size(range = c(4, 10)) +

    scale_y_discrete(
      labels = function(x)
        vapply(x, function(s)
          paste(strwrap(s, 45), collapse = "\n"),
          character(1))
    ) +

    labs(
      title = paste(
        direction,
        "Genes - KEGG Pathway Enrichment"
      ),
      subtitle = "GSE52778 | Dexamethasone response",
      x = "Gene ratio",
      y = NULL,
      color = "-log10(FDR)",
      size = "Gene count"
    ) +

    theme_minimal(base_size = 13) +

    theme(
      plot.title = element_text(
        face = "bold", size = 18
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
}

run_kegg(up, "Upregulated")

run_kegg(down, "Downregulated")

capture.output(
  Sys.Date(),
  sessionInfo(),
  file = "results/KEGG/session.txt"
)

cat("\nKEGG enrichment completed successfully\n")
