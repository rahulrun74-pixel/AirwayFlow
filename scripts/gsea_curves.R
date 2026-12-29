library(clusterProfiler)
library(enrichplot)
library(ggplot2)

gsea <- readRDS("results/GSEA/gsea_results.rds")

res <- as.data.frame(gsea)

sig <- subset(
  res,
  !is.na(p.adjust) & p.adjust < 0.05
)

sig <- sig[order(sig$p.adjust), ]

for (i in seq_len(nrow(sig))) {

  id <- sig$ID[i]

  pathway <- sig$Description[i]

  nes <- round(sig$NES[i], 3)

  fdr <- format(
    sig$p.adjust[i],
    scientific = TRUE,
    digits = 3
  )

  title_text <- paste0(
    paste(strwrap(pathway, 60), collapse = "\n"),
    "\nNES = ", nes,
    " | FDR = ", fdr
  )

  colour <- ifelse(
    nes > 0,
    "#DC2626",
    "#2563EB"
  )

  curve <- gseaplot2(
    gsea,
    geneSetID = id,
    title = title_text,
    color = colour,
    base_size = 13,
    pvalue_table = FALSE
  )

  ggsave(
    filename = paste0(
      "results/GSEA/",
      id, "_curve.png"
    ),
    plot = curve,
    width = 12,
    height = 8,
    dpi = 300
  )

  cat("Completed:", pathway, "\n")
}

capture.output(
  sessionInfo(),
  file = "results/GSEA/curve_session.txt"
)

cat("\nAll GSEA curves generated successfully\n")
