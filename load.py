"""Data loaders for the UC Multiomics Atlas Streamlit app."""
from __future__ import annotations
import json
from pathlib import Path
import pandas as pd
import streamlit as st

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] if len(HERE.parents) > 1 else HERE
if (ROOT / "data" / "processed").is_dir():
    # project / structured bundle layout: app/src/load.py, data/..., results/...
    PROC = ROOT / "data" / "processed"
    TABLES = ROOT / "results" / "tables"
    META = ROOT / "data" / "metadata"
else:
    # flat layout: every file beside app.py (e.g. a repository built by web upload)
    ROOT = PROC = TABLES = META = HERE


@st.cache_data
def panel():
    with open(META / "transporter_panel.json") as f:
        d = json.load(f)
    return d


@st.cache_data
def panel_df():
    d = panel()["panel"]
    return pd.DataFrame(d)


@st.cache_data
def de_all():
    return pd.read_csv(TABLES / "transporter_DE_all_cohorts.csv")


@st.cache_data
def trend():
    return pd.read_csv(TABLES / "transporter_activity_trend_GSE75214.csv")


@st.cache_data
def metab_da():
    return pd.read_csv(TABLES / "metabolite_DA_hmp2_UC_vs_nonIBD.csv")


@st.cache_data
def corr():
    return pd.read_csv(TABLES / "metabolite_gene_correlations_hmp2.csv")


@st.cache_data
def mbx_catalog():
    return pd.read_csv(PROC / "hmp2_mbx_catalog.csv")


@st.cache_data
def gse75214_expr():
    return pd.read_csv(PROC / "gse75214_panel_expr.csv", index_col=0)


@st.cache_data
def gse87466_expr():
    return pd.read_csv(PROC / "gse87466_panel_expr.csv", index_col=0)


@st.cache_data
def hmp2_htx():
    return pd.read_csv(PROC / "hmp2_htx_panel.csv", index_col=0)


@st.cache_data
def hmp2_mbx():
    return pd.read_csv(PROC / "hmp2_mbx_panel.csv", index_col=0)


@st.cache_data
def subject_htx():
    return pd.read_csv(PROC / "hmp2_subject_htx.csv", index_col=0)


@st.cache_data
def subject_mbx():
    return pd.read_csv(PROC / "hmp2_subject_mbx.csv", index_col=0)


@st.cache_data
def subject_mbx_tm():
    """Participant-level stool medians restricted to specimens within +/-4 weeks of a colonic biopsy."""
    return pd.read_csv(PROC / "hmp2_subject_mbx_timematched.csv", index_col=0)


@st.cache_data
def mucosal_expr():
    """Uninflamed-mucosa cohorts (GSE38713, GSE9452, GSE13367 biopsy/colonocytes, GSE11223)."""
    return pd.read_csv(PROC / "uninflamed_panel_expr.csv", index_col=0)


@st.cache_data
def mucosal_de():
    return pd.read_csv(TABLES / "transporter_inflammation_status_DE.csv")


@st.cache_data
def mucosal_meta():
    return pd.read_csv(TABLES / "transporter_inflammation_status_meta.csv")


@st.cache_data
def gse11223_within():
    return pd.read_csv(TABLES / "transporter_GSE11223_mixed_model.csv")


@st.cache_data
def provenance():
    out = {}
    for f in ["hmp2_provenance.json", "gse75214_provenance.json", "gse87466_provenance.json",
              "uninflamed_provenance.json"]:
        p = PROC / f
        if p.exists():
            out[f] = json.load(open(p))
    for name, f in [("statistics", "statistics_provenance.json"),
                    ("statistics_uninflamed", "statistics_uninflamed_provenance.json")]:
        sp = TABLES / f
        if sp.exists():
            out[name] = json.load(open(sp))
    return out
