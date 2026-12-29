# AirwayFlow

**Rahul G P · RNA-seq analysis with Nextflow, Docker, DESeq2 and Streamlit**

How does dexamethasone exposure change gene expression in human airway smooth muscle cells? This project compares treated and untreated samples from four matched cell lines in [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778). It starts with the gene counts distributed in the [airway package](https://bioconductor.org/packages/airway/). Raw-read QC and alignment are outside its scope.

![Volcano plot of dexamethasone-associated gene expression](automated_results/results/annotated_volcano.png)

## Findings

Of 16,139 retained genes, 15,826 had adjusted p-values. At BH-adjusted p < 0.05 and absolute log2 fold change ≥ 1, **490 genes had higher expression and 461 had lower expression** after treatment. The effect-size cutoff was applied after testing against zero.

Cytokine activity was overrepresented among genes with lower expression. Extracellular matrix terms appeared in both directions. These findings describe RNA abundance across four pairs. They do not establish pathway activity, clinical benefit or replication in independent samples.

## Explore the saved results

The dashboard reads the included snapshot locally. Use the Python version recorded in PYTHON_VERSION.txt.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run airwayflow_v2.py --server.address 127.0.0.1
```

Open [the dashboard](http://localhost:8501), search for DUSP1 and compare the results after changing the fold-change cutoff. The live controls affect the volcano plot and gene table. The heatmap and enrichment views show saved analyses.

## Reproduce the workflow

The original run completed eight tasks in 6 min 18 s using Nextflow 26.04.6 on Ubuntu under WSL2. Runtime depends on hardware, network and cache state. Install Nextflow, a compatible Java runtime and Docker. Internet access is required for image builds and KEGG. Run from the repository root.

```bash
docker build -t airwayflow:1 .
docker build -f Dockerfile.annotation -t airwayflow:2 .
docker build -f Dockerfile.visual -t airwayflow:3 .
docker build -f Dockerfile.enrichment -t airwayflow:4 .
python3 scripts/test_report.py
nextflow -c automation.config run full_pipeline.nf --outdir rerun -resume
```

The separate rerun folder preserves the dashboard snapshot. KEGG annotations and package versions can change. Inspect the new tables before replacing any saved results.

```mermaid
flowchart TD
    A[Paired count data] --> B[DESeq2 and PCA]
    B --> C[HTML report]
    B --> D[Gene annotation]
    D --> E[Volcano and heatmap]
    D --> F[GO and KEGG overrepresentation]
    D --> G[Ranked KEGG GSEA]
```

DESeq2 uses the paired design `~ cell + dex`. Genes need at least 10 counts in at least four samples. GO and KEGG use separate higher and lower lists against eligible mapped genes. GSEA ranks genes by signed Wald statistic. For duplicate Entrez IDs the row with the highest mean expression is retained.

## References

- [DESeq2](https://doi.org/10.1186/s13059-014-0550-8)
- [clusterProfiler 4.0](https://doi.org/10.1016/j.xinn.2021.100141)
- [Nextflow](https://doi.org/10.1038/nbt.3820)
- [fgsea](https://doi.org/10.1101/060012)
