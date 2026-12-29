library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(ggplot2)
library(BiocParallel)

register(SerialParam())

set.seed(42)
options(timeout = 300)

dir.create("results/GSEA", showWarnings = FALSE)

df <- read.csv(
  "results/annotated_all_genes.csv",
  colClasses = c(ENTREZID = "character")
)

stopifnot("stat" %in% names(df))

df <- subset(
  df,
  !is.na(ENTREZID) &
  ENTREZID != "" &
  is.finite(stat) &
  !is.na(pvalue)
)

# Retain the highest mean-expression entry
# when multiple rows map to the same Entrez ID

df <- df[order(-df$baseMean, df$gene), ]

df <- df[!duplicated(df$ENTREZID), ]

geneList <- df$stat

names(geneList) <- df$ENTREZID

geneList <- sort(
  geneList,
  decreasing = TRUE
)

cat("Total ranked genes:",
    length(geneList), "\n")

write.csv(
  data.frame(
    EntrezID = names(geneList),
    Statistic = as.numeric(geneList)
  ),
  "results/GSEA/ranked_genes.csv",
  row.names = FALSE
)

gsea <- gseKEGG(
  geneList = geneList,
  organism = "hsa",
  keyType = "kegg",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = TRUE,
  seed = TRUE,
  by = "fgsea"
)

if (is.null(gsea)) {
  stop("No GSEA result returned. Check gene mapping.")
}

saveRDS(
  gsea,
  "results/GSEA/gsea_results.rds"
)

res <- as.data.frame(gsea)

write.csv(
  res,
  "results/GSEA/all_pathways.csv",
  row.names = FALSE
)

sig <- subset(
  res,
  !is.na(p.adjust) & p.adjust < 0.05
)

sig <- sig[order(sig$p.adjust), ]

write.csv(
  sig,
  "results/GSEA/significant_pathways.csv",
  row.names = FALSE
)

positive <- subset(sig, NES > 0)

negative <- subset(sig, NES < 0)

cat("\n===== GSEA SUMMARY =====\n")

cat("Significant pathways:",
    nrow(sig), "\n")

cat("Positive NES:",
    nrow(positive), "\n")

cat("Negative NES:",
    nrow(negative), "\n")

print(head(
  sig[, c(
    "ID",
    "Description",
    "NES",
    "p.adjust"
  )], 20
))

if (nrow(sig) > 0) {

  top <- rbind(
    head(positive, 10),
    head(negative, 10)
  )

  p <- ggplot(
    top,
    aes(
      x = NES,
      y = reorder(Description, NES),
      fill = NES
    )
  ) +

    geom_col(width = 0.75) +

    scale_fill_gradient2(
      low = "#2563EB",
      mid = "white",
      high = "#DC2626",
      midpoint = 0
    ) +

    geom_vline(
      xintercept = 0,
      color = "black"
    ) +

    labs(
      title = "Gene Set Enrichment Analysis",
      subtitle = "GSE52778 | Dexamethasone response",
      x = "Normalized Enrichment Score",
      y = NULL,
      fill = "NES"
    ) +

    theme_minimal(base_size = 12) +

    theme(
      plot.title = element_text(
        face = "bold", size = 18
      )
    )

  ggsave(
    "results/GSEA/GSEA_summary.png",
    p,
    width = 15,
    height = 10,
    dpi = 300
  )

  ggsave(
    "results/GSEA/GSEA_summary.pdf",
    p,
    width = 15,
    height = 10
  )

  for (id in head(sig$ID, 5)) {

    pathway <- sig$Description[
      match(id, sig$ID)
    ]

    curve <- gseaplot2(
      gsea,
      geneSetID = id,
      title = pathway,
      pvalue_table = FALSE
    )

    ggsave(
      paste0(
        "results/GSEA/",
        id, "_curve.png"
      ),
      plot = curve,
      width = 12,
      height = 8,
      dpi = 300
    )
  }
}

capture.output(
  Sys.Date(),
  sessionInfo(),
  file = "results/GSEA/session.txt"
)

cat("\nGSEA completed successfully\n")
