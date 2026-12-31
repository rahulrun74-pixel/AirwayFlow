# CountGuard | RNA-seq count-level QC

A lightweight preflight tool for RNA-seq gene count matrices, designed as a companion to [AirwayFlow](https://github.com/rahulrun74-pixel/AirwayFlow). Detect sample sheet mistakes and review unusual samples before downstream differential-expression analysis.

## What it does
- Validates unique gene/sample IDs, finite nonnegative integer counts, and exact metadata matches; reorders metadata to the matrix by ID.
- Calculates assigned library size, detected genes, and zero fraction.
- Flags zero libraries, unusually low depth, and high zero fractions for manual review.
- Creates log2(CPM + 1) exploratory PCA and Pearson sample-correlation plots.
- Writes a self-contained HTML report, CSV and JSON summary, with no server or external data upload.

## Run
Python 3.10+ (Windows, macOS, Linux).

```bash
python -m pip install -r requirements.txt
python countguard.py --counts example/counts.csv --metadata example/metadata.csv --out results
python -m unittest discover -s tests -v
```

Open `results/report.html` in a browser. The example uses **synthetic** data: 400 simulated genes and seven samples. The deliberately low-depth sample TRT_low (871 counts, 251 detected genes) is flagged; six others pass the default review heuristics. This demonstrates the workflow, not a biological discovery.

## Input format

Counts, CSV or TSV (first column must be `gene_id`; remaining column headers are sample IDs):
```csv
gene_id,S1,S2
GENE001,120,95
GENE002,0,22
```

Metadata, CSV or TSV:
```csv
sample_id,condition
S2,treated
S1,control
```

Sample IDs must match exactly; metadata row order may differ.

## Method and interpretation

Default low-depth flag: less than 25% of the median *positive* library size. High zero fraction: more than 80% of genes have zero counts. Both are adjustable:
```bash
python countguard.py --counts counts.tsv --metadata samples.tsv --out qc --low-depth-fraction 0.25 --zero-fraction 0.8
```
These are transparent heuristics, not accepted universal RNA-seq thresholds. A flagged sample requires investigation; do not automatically discard it. PCA uses up to 500 nonconstant genes ranked by variance on log2(CPM + 1), with centered expression and no feature scaling. Zero-library samples are flagged and omitted from PCA/correlation; PCA is skipped when insufficient data remain. Correlation uses all genes.

## Scope
This tool starts with assigned gene-level counts; it is not raw-read QC, alignment QC, contamination screening, differential expression, or a clinical tool. Read-level metrics still need dedicated tools. Exploratory CPM does not replace a modeled normalization or replicate-aware inference.

## Reproducibility
`example/make_demo.py` regenerates the deterministic simulated dataset using seed 42. Unit tests cover mismatched metadata, duplicate IDs, invalid counts, reordering, zero-library behavior and the example CLI run.
