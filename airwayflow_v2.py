"""AirwayFlow • run from the project root with streamlit run airwayflow_v2.py"""
from pathlib import Path
import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

st.set_page_config(page_title="AirwayFlow · GSE52778", layout="wide")
base = Path(__file__).resolve().parent
root = base / "automated_results"
data = root / "results"
st.markdown("""
<style>
.block-container {padding-top:3.7rem;padding-bottom:2rem;max-width:1480px}
.af {background:linear-gradient(105deg,#092638,#124852);color:white;border-radius:14px;padding:18px 24px;border-left:5px solid #32d4ba}
.af b {font-size:1.75rem;letter-spacing:-.6px}
.af small {color:#8ae7d6;font-weight:600;letter-spacing:1.3px}
.af div {margin-top:4px;font-size:15px;line-height:1.5}
[data-testid="stMetricValue"] {font-variant-numeric:tabular-nums}
</style>
<div class="af"><small>GSE52778 &nbsp; / &nbsp; HUMAN AIRWAY SMOOTH MUSCLE</small><br>
<b>AirwayFlow</b><div>Dexamethasone vs untreated &nbsp; · &nbsp; 4 matched pairs &nbsp; · &nbsp; RNA-seq analysis by Rahul G P</div></div>
""",unsafe_allow_html=True)

@st.cache_data(show_spinner=False)
def read(path, stamp):
    return pd.read_csv(path,sep="\t" if path.suffix==".tsv" else ",")

def load(path):
    if not path.is_file():
        st.error(f"Missing {path.relative_to(base)}. Place this app beside full_pipeline.nf and check the automated run.")
        st.stop()
    return read(path,path.stat().st_mtime_ns)

def download(path):
    st.download_button("Download "+path.name,path.read_bytes(),file_name=path.name)

def showplot(fig):
    fig.update_layout(template="plotly_white",paper_bgcolor="#f7fafc",plot_bgcolor="#f7fafc",
        font=dict(color="#153349",size=13),margin=dict(t=14,l=15,r=20,b=15),
        legend=dict(orientation="h",y=1.02,yanchor="bottom",title_text=""),
        hoverlabel=dict(bgcolor="#ffffff",font_color="#112c40"))
    fig.update_xaxes(gridcolor="#e0e9ef",zerolinecolor="#bacbd6")
    fig.update_yaxes(gridcolor="#e0e9ef")
    st.plotly_chart(fig,theme=None,width="stretch",config={"displaylogo":False})

for key in ("q","fc"):
    if key in st.session_state:
        st.session_state[key]=st.session_state[key]
page=st.radio("Analysis view",["Volcano","Genes","Heatmap","GO","KEGG","GSEA","Sample QC"],horizontal=True)
if page in ("Volcano","Genes"):
    raw=load(data/"annotated_all_genes.csv")
    d=raw.dropna(subset=["padj","log2FoldChange"]).copy()
    def reset():
        st.session_state.q=.05
        st.session_state.fc=1.
    if "q" not in st.session_state:
        reset()
    a,b,c=st.columns([2,3,1],vertical_alignment="center")
    q=a.selectbox("Adjusted p below",[.001,.01,.05,.1],key="q")
    fc=b.slider("Minimum absolute log₂ fold change",.5,5.,step=.5,key="fc")
    c.button("Reset",on_click=reset)
    up=(d.padj<q)&(d.log2FoldChange>=fc)
    down=(d.padj<q)&(d.log2FoldChange<=-fc)
    d["Direction"]=np.select([up,down],["Higher","Lower"],default="Other")
    d["Label"]=d.SYMBOL.fillna(d.gene)
    for col,label,n in zip(st.columns(4),["With adjusted p","Selected genes","Higher","Lower"],
                            [len(d),(up|down).sum(),up.sum(),down.sum()]):
        col.metric(label,f"{n:,}",border=True)
    if page=="Volcano":
        d["Score"]=-np.log10(d.padj.clip(lower=1e-300))
        fig=px.scatter(d,x="log2FoldChange",y="Score",color="Direction",hover_name="Label",
            hover_data={"gene":True,"padj":":.3g","log2FoldChange":":.2f","Score":False},
            category_orders={"Direction":["Other","Lower","Higher"]},
            labels={"Score":"−log₁₀ adjusted p","log2FoldChange":"log₂ fold change"},
            color_discrete_map={"Higher":"#c63948","Lower":"#155fc0","Other":"#91a3b3"},height=455,render_mode="webgl")
        for trace in fig.data:
            trace.update(marker=dict(size=4 if trace.name=="Other" else 7,opacity=.5 if trace.name=="Other" else .85))
        for x in [-fc,fc]:
            fig.add_vline(x=x,line_dash="dash",line_width=1.4,line_color="#485e71")
        fig.add_hline(y=-np.log10(q),line_dash="dash",line_width=1.4,line_color="#485e71")
        showplot(fig)
        st.caption("Hover for gene IDs and statistics. Positive fold changes indicate higher expression after treatment. Select a legend item to hide or show a group.")
    else:
        a,b=st.columns([2,1])
        term=a.text_input("Gene symbol or Ensembl ID",placeholder="Try DUSP1").strip()
        group=b.selectbox("Show",["All","Selected","Higher","Lower","Other"])
        if group!="All":
            d=d[d.Direction.ne("Other") if group=="Selected" else d.Direction.eq(group)]
        if term:
            d=d[d.Label.str.contains(term,case=False,regex=False)|d.gene.str.contains(term,case=False,regex=False)]
        d=d.sort_values("padj").drop(columns="Label")
        front=["SYMBOL","gene","Direction","log2FoldChange","padj"]
        d=d[front+[k for k in d if k not in front]]
        st.dataframe(d,width="stretch",hide_index=True)
        st.download_button(f"Download {len(d):,} displayed rows",d.to_csv(index=False),"filtered_genes.csv","text/csv")
    st.caption(f"{len(raw)-len(raw.dropna(subset=['padj','log2FoldChange'])):,} rows lack an adjusted p-value or fold change. Filters apply to Volcano and Genes only.")
elif page=="Sample QC":
    s=load(root/"samples.tsv")
    s["Condition"]=s.group.replace({"trt":"Treated","untrt":"Untreated"})
    showplot(px.bar(s,x="line",y="counts",color="Condition",barmode="group",hover_data=["sample","detected"],
        labels={"line":"Cell line","counts":"Summed gene counts"},color_discrete_map={"Treated":"#04796e","Untreated":"#4676b7"}))
    st.dataframe(s,width="stretch",hide_index=True)
    for name in ["pca.pdf","samples.tsv","session.txt","report.html"]:
        if (root/name).is_file():
            download(root/name)
else:
    st.caption("Saved analysis • GSEA uses the ranked Wald statistics. Heatmap, GO and KEGG use adjusted p < 0.05 and |log₂ fold change| ≥ 1. Changing the live filters leaves these outputs unchanged.")
    if page=="Heatmap":
        p=data/"annotated_heatmap.png"
        if p.is_file():
            st.image(str(p),width=840)
            download(p)
        else:
            st.warning("Annotated heatmap missing.")
    else:
        folder=data/page
        plots=sorted(folder.glob("*.png"),key=lambda p:("summary" not in p.name,p.name))
        tables=sorted(folder.glob("*.csv"),key=lambda p:("significant" not in p.name,p.name))
        if plots:
            p=st.selectbox("Figure",plots,format_func=lambda p:p.stem.replace("_"," "))
            st.image(str(p),width=990)
            download(p)
        if tables:
            p=st.selectbox("Results table",tables,format_func=lambda p:p.stem.replace("_"," "))
            st.dataframe(load(p),width="stretch",hide_index=True)
            download(p)
        if not plots and not tables:
            st.warning(f"No saved {page} outputs found.")
st.markdown("[Study record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) · DESeq2 paired model · Nextflow · Docker")
