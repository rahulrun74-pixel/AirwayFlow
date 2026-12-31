"""Count-level RNA-seq preflight checks. Not a clinical or raw-read QC tool."""
from __future__ import annotations
import argparse
import base64
import csv
import html
import io
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def read_table(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    with path.open(encoding="utf-8-sig", newline="") as file:
        header = next(csv.reader(file, delimiter=sep), [])
    if not header or any(not field.strip() for field in header):
        raise ValueError(f"{path.name}: blank or missing header")
    if len(set(header)) != len(header):
        raise ValueError(f"{path.name}: duplicate column names")
    table = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    if table.empty:
        raise ValueError(f"{path.name}: no data rows")
    return table

def load_inputs(count_path: Path, meta_path: Path) -> tuple[pd.DataFrame,pd.DataFrame]:
    raw, meta = read_table(count_path), read_table(meta_path)
    if raw.columns[0] != "gene_id" or raw.shape[1] < 3:
        raise ValueError("Counts must start with gene_id and have at least two sample columns")
    if not {"sample_id","condition"}.issubset(meta.columns):
        raise ValueError("Metadata requires sample_id and condition")
    for table, column in [(raw,"gene_id"), (meta,"sample_id")]:
        if table[column].str.strip().eq("").any() or table[column].duplicated().any():
            raise ValueError(f"{column}: empty or duplicate identifier")
        if not table[column].eq(table[column].str.strip()).all():
            raise ValueError(f"{column}: leading/trailing whitespace")
    if meta.condition.str.strip().eq("").any():
        raise ValueError("Empty condition")
    samples = list(raw.columns[1:])
    if set(samples) != set(meta.sample_id):
        missing = sorted(set(samples)-set(meta.sample_id))
        extra = sorted(set(meta.sample_id)-set(samples))
        raise ValueError(f"Sample mismatch: missing metadata={missing}; extra metadata={extra}")
    values = raw.iloc[:,1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError("Counts must be finite, nonnegative integers; blanks are not zero")
    if (values > 2**53-1).any():
        raise ValueError("Counts exceed exact integer precision")
    counts = pd.DataFrame(values, index=raw.gene_id, columns=samples)
    return counts, meta.set_index("sample_id").loc[samples]

def summarize(counts: pd.DataFrame, meta: pd.DataFrame, low_depth_fraction: float=.25,
              zero_fraction: float=.8) -> pd.DataFrame:
    if not 0 < low_depth_fraction <= 1 or not 0 <= zero_fraction <= 1:
        raise ValueError("Thresholds must be fractions in (0,1] and [0,1]")
    libsize = counts.sum()
    detected = (counts > 0).sum()
    zeros = (counts == 0).mean()
    positive = libsize[libsize > 0]
    median = float(positive.median()) if len(positive) else 0.0
    flags = []
    for sample in counts:
        reasons = []
        if libsize[sample] == 0: reasons.append("ZERO_LIBRARY")
        elif libsize[sample] < low_depth_fraction * median: reasons.append("LOW_RELATIVE_DEPTH")
        if zeros[sample] > zero_fraction: reasons.append("HIGH_ZERO_FRACTION")
        flags.append("; ".join(reasons) or "OK")
    return pd.DataFrame({"sample_id":list(counts), "condition":meta.condition.to_numpy(),
                         "library_size":libsize.astype("int64").to_numpy(),
                         "detected_genes":detected.to_numpy(),
                         "zero_fraction":zeros.round(4).to_numpy(),"flag":flags})

def transformed(counts: pd.DataFrame) -> pd.DataFrame:
    positive = counts.loc[:,counts.sum() > 0]
    return np.log2(positive.div(positive.sum(),axis=1)*1e6+1)

def pca(logcpm: pd.DataFrame, max_genes: int=500):
    if logcpm.shape[1] < 3: return None
    variance = logcpm.var(axis=1)
    genes = variance[variance > 0].nlargest(max_genes).index
    if len(genes) < 2: return None
    x = logcpm.loc[genes].to_numpy().T
    x -= x.mean(axis=0)
    u,s,_ = np.linalg.svd(x,full_matrices=False)
    if np.sum(s*s) <= 0: return None
    coords = u[:,:2]*s[:2]
    return coords, (s[:2]**2/(s**2).sum())*100, len(genes)

def figure_image(fig):
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=130, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return "data:image/png;base64,"+base64.b64encode(buffer.getvalue()).decode("ascii")

def plots(counts,meta,summary):
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                         "axes.labelcolor":"#243247","text.color":"#243247"})
    names = summary.sample_id
    colors = ["#e0873e" if flag != "OK" else "#167f84" for flag in summary.flag]
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.5), layout="constrained")
    ax[0].bar(names,summary.library_size,color=colors); ax[0].set_title("Library size")
    ax[0].set_ylabel("Total assigned counts"); ax[0].tick_params(axis="x",rotation=35)
    ax[1].bar(names,summary.detected_genes,color=colors); ax[1].set_title("Detected genes")
    ax[1].set_ylabel("Genes with count > 0"); ax[1].tick_params(axis="x",rotation=35)
    images = [("Sample overview",figure_image(fig),"Orange indicates a heuristic review flag, not automatic rejection.")]
    logcpm = transformed(counts)
    result = pca(logcpm)
    if result is not None:
        coords, exp, n = result
        fig, ax = plt.subplots(figsize=(7,4.6),layout="constrained")
        for cond in meta.loc[logcpm.columns,"condition"].unique():
            mask = meta.loc[logcpm.columns,"condition"].to_numpy()==cond
            ax.scatter(coords[mask,0],coords[mask,1],label=cond,s=58,alpha=.85)
        for name,(x,y) in zip(logcpm.columns,coords):
            ax.annotate(name,(x,y),xytext=(5,5),textcoords="offset points",fontsize=8)
        ax.set_xlabel(f"PC1 ({exp[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({exp[1]:.1f}%)")
        ax.legend(frameon=False); ax.set_title("Exploratory sample PCA")
        images.append(("PCA",figure_image(fig),f"Most variable {n} genes, log2(CPM + 1), centered but not scaled. Zero libraries omitted."))
    if logcpm.shape[1] >= 2:
        corr=logcpm.corr()
        fig, ax=plt.subplots(figsize=(6,5),layout="constrained")
        mat=ax.imshow(corr.to_numpy(),vmin=-1,vmax=1,cmap="RdBu_r")
        ax.set_xticks(range(len(corr)),corr.columns,rotation=35,ha="right")
        ax.set_yticks(range(len(corr)),corr.index); ax.set_title("Sample Pearson correlation")
        fig.colorbar(mat,ax=ax,shrink=.8)
        images.append(("Sample correlation",figure_image(fig),"Pearson correlation across all genes on log2(CPM + 1). Undefined correlations are blank."))
    return images

def export_report(counts,meta,summary,output,low_depth_fraction,zero_fraction):
    output.mkdir(parents=True,exist_ok=True)
    summary.to_csv(output/"sample_qc.csv",index=False)
    images=plots(counts,meta,summary)
    flags=int((summary.flag!="OK").sum())
    table=summary.to_html(index=False,escape=True,classes="qc",border=0)
    sections="\n".join(f'<section><h2>{html.escape(title)}</h2><img alt="{html.escape(title)}" src="{image}"><p>{html.escape(note)}</p></section>' for title,image,note in images)
    style="""body{margin:0;background:#f0f5f7;font:16px system-ui;color:#243247}main{max-width:1080px;margin:auto;padding:28px}header{background:#123740;color:white;border-radius:18px;padding:28px}header p{color:#cae9e9}h1{font-size:38px;margin:0}h2{font-size:21px} .kpis{display:flex;gap:12px;flex-wrap:wrap;margin:20px 0}.kpi{background:white;flex:1;min-width:150px;padding:18px;border-radius:14px}.kpi strong{display:block;color:#167f84;font-size:30px}section{background:white;padding:18px;border-radius:14px;margin:15px 0;overflow:auto}img{max-width:100%;display:block}table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:10px;text-align:left;border-bottom:1px solid #dbe8eb}th{color:#123740;background:#e6f0f1}.note{color:#586675;font-size:14px}"""
    report=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>CountGuard QC report</title><style>{style}</style><main><header><h1>CountGuard</h1><p>RNA-seq count matrix preflight | Exploratory quality-control report</p></header><div class="kpis"><div class="kpi">Genes<strong>{len(counts):,}</strong></div><div class="kpi">Samples<strong>{counts.shape[1]}</strong></div><div class="kpi">Review flags<strong>{flags}</strong></div></div><section><h2>Sample-level findings</h2>{table}<p class="note">Low depth: below {low_depth_fraction:.0%} of positive-library median. High zero fraction: above {zero_fraction:.0%}. Thresholds are configurable review heuristics and are not validated exclusion rules.</p></section>{sections}<section><h2>Interpretation & limitations</h2><p>Inspect flagged samples with biological context and sequencing QC before excluding them. CountGuard starts from gene-level counts. It does not assess read base quality, alignment, contamination, clinical validity, or differential expression. CPM is exploratory and does not replace a DESeq2 model.</p></section></main></html>"""
    (output/"report.html").write_text(report,encoding="utf-8")
    (output/"run_info.json").write_text(json.dumps({"genes":len(counts),"samples":counts.shape[1],"flagged_samples":flags,"low_depth_fraction":low_depth_fraction,"zero_fraction":zero_fraction},indent=2)+"\n")

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts",type=Path,required=True)
    parser.add_argument("--metadata",type=Path,required=True)
    parser.add_argument("--out",type=Path,default=Path("results"))
    parser.add_argument("--low-depth-fraction",type=float,default=.25)
    parser.add_argument("--zero-fraction",type=float,default=.8)
    args=parser.parse_args(argv)
    try:
        counts,meta=load_inputs(args.counts,args.metadata)
        summary=summarize(counts,meta,args.low_depth_fraction,args.zero_fraction)
        export_report(counts,meta,summary,args.out,args.low_depth_fraction,args.zero_fraction)
    except (ValueError,OSError) as exc:
        parser.exit(2,f"Input/QC error: {exc}\n")
    print(f"{len(counts)} genes | {counts.shape[1]} samples | {(summary.flag!='OK').sum()} review flags")
    print(f"Report: {args.out/'report.html'}")
    return 0

if __name__=="__main__":
    raise SystemExit(main())
