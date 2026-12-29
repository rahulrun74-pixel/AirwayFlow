"""Render the paired study or a clearly labelled synthetic preview."""
import csv
from html import escape
from pathlib import Path
import sys
from math import isfinite

def read(name):
    with open(name, encoding="utf8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def render(samples, genes, demo=False):
    pairs = {(s["line"], s["group"]) for s in samples}
    lines = sorted({s["line"] for s in samples})
    if len(lines)!=4 or len(samples)!=8 or pairs!={(l,g) for l in lines for g in ("trt","untrt")}:
        raise ValueError("Expected four complete pairs")
    hits = []
    tested = 0
    for row in genes:
        if row["padj"] == "NA":
            continue
        q, fc = float(row["padj"]), float(row["log2FoldChange"])
        if not 0 <= q <= 1 or not isfinite(fc):
            raise ValueError("Invalid statistic")
        tested += 1
        if q < .05 and abs(fc) >= 1:
            hits.append((q, row["gene"], fc))
    hits.sort()
    up = sum(fc>0 for _,_,fc in hits)
    title = "SIMULATED EXAMPLE · NO STUDY RESULTS" if demo else "GSE52778 · AIRWAY SMOOTH MUSCLE"
    page = f"""<!doctype html><meta charset=utf-8><meta name=viewport content="width=device-width,initial-scale=1">
    <title>AirwayFlow | {title}</title><style>
    body{{background:#eef4f5;color:#132d40;font:16px/1.5 system-ui;margin:5% auto;padding:0 5%;max-width:840px}}
    header,section{{background:white;border-radius:16px;padding:4%;margin:16px 0}}
    header{{background:#13334a;color:white}}strong{{color:#73e3cb;letter-spacing:1px}}
    h1,h2{{line-height:1.2;margin:12px 0}}b{{font-size:1.5rem;color:#097563}}
    table{{width:100%;text-align:right;border-collapse:collapse}}td,th{{padding:7px;border-bottom:1px solid #dae5ea}}
    td:first-child,th:first-child{{text-align:left;overflow-wrap:anywhere}}
    i{{display:inline-block;height:10px;border-radius:3px}}
    </style><header><strong>{title}</strong><h1>AirwayFlow</h1>
    Dexamethasone versus untreated cells · 4 matched cell lines</header>
    <section><h2>Expression changes</h2><b>{up:,} higher &nbsp; {len(hits)-up:,} lower</b>
    <p>{tested:,} of {len(genes):,} retained genes have adjusted p-values.
    The shortlist requires a Benjamini–Hochberg adjusted p-value below 0.05 and
    an absolute log₂ fold change of at least 1. The effect cutoff is applied after testing against zero.</p>
    DESeq2 accounts for cell line before estimating treatment effects. Positive values indicate higher expression with treatment.</section>
    <section><h2>Library sizes</h2>Summed gene counts before filtering, in millions. Blue shows untreated cells and green shows treated cells."""
    peak=max(float(s["counts"]) for s in samples)
    for line in lines:
        page+=f'<p>{escape(line)}'
        for s in sorted((s for s in samples if s["line"]==line),key=lambda s:s["group"],reverse=True):
            color = "#2072a5" if s["group"]=="untrt" else "#109880"
            n=float(s["counts"])
            page+=f'<br><i style="width:{70*n/peak:.2f}%;background:{color}"></i> {n/1e6:.2f} M'
        page+='</p>'
    page+='</section><section><h2>Leading genes by adjusted p-value</h2><table><tr><th>Gene</th><th>log₂ FC</th><th>Adjusted p</th></tr>'
    for q,g,fc in hits[:10]:
        page+=f'<tr><td>{escape(g)}</td><td>{fc:+.2f}</td><td>{q:.3g}</td></tr>'
    if not hits:
        page+='<tr><td colspan="3">No genes passed both thresholds.</td></tr>'
    return page+'</table></section>AirwayFlow · Exploratory analysis of cultured cells. No clinical conclusions.'

if __name__=="__main__":
    demo = "--demo" in sys.argv
    if demo:
        samples = [dict(line=f"Example {i}",group=g,counts=18000000+i*1300000+j*1700000)
                   for i in range(1,5) for j,g in enumerate(("untrt","trt"))]
        genes = [dict(gene=f"Demo_{i}",padj=q,log2FoldChange=f)
                 for i,(q,f) in enumerate([(.001,2),(.004,-1.7),(.021,1),(.07,2),("NA",0),(.03,.2)])]
    else:
        samples,genes=read("samples.tsv"),read("genes.tsv")
    Path("preview.html" if demo else "report.html").write_text(render(samples,genes,demo),encoding="utf8")
