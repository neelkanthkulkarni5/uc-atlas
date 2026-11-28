"""UC Multiomics Atlas — interactive platform linking the intestinal metabolome to
epithelial transporter/barrier gene expression in ulcerative colitis.

Run:  streamlit run app.py   (from the app/ directory)
Data: seven public cohorts (six GEO series + iHMP/HMP2), processed by scripts/ into
../data/processed & ../results/tables (or all files beside app.py in a flat deployment).
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent / "src"))
import load as L

st.set_page_config(page_title="UC Multiomics Atlas", layout="wide", page_icon="🧬")

PANEL = L.panel_df()
ALL_FILTERS = PANEL["filter"].tolist()
F2S = dict(zip(PANEL["filter"], PANEL["symbol"]))
S2F = {v: k for k, v in F2S.items()}
LINKMAP = L.panel()  # full json for pathway links

# ---------------------------------------------------------------- sidebar
st.sidebar.title("🧬 UC Multiomics Atlas")
st.sidebar.caption("Metabolome ↔ transporter gene expression in ulcerative colitis")
page = st.sidebar.radio("Page", [
    "Overview",
    "Transporter expression",
    "Uninflamed mucosa",
    "Stool metabolome",
    "Metabolite–gene integration",
    "Data & provenance",
])
st.sidebar.markdown("### Transporter filters")
sel = st.sidebar.multiselect(
    "Select transporters (narrows every view)",
    ALL_FILTERS, default=ALL_FILTERS,
    format_func=lambda f: f"{f} ({F2S[f]})")
if not sel:
    sel = ALL_FILTERS
sel_syms = [F2S[f] for f in sel]
st.sidebar.markdown("---")
st.sidebar.caption("Cohorts: GSE75214 (n=194), GSE87466 (n=108), HMP2/iHMP (colonic biopsy tx + "
                   "stool MBX, 90 paired participants);uninflamed-mucosa cohorts GSE38713 (n=43), GSE9452 (n=26), "
                   "GSE13367 (27 biopsies + 27 colonocyte isolates), GSE11223 (186 colon biopsies).")


def linked_metabolites(filters):
    """Metabolites whose linked_filters intersect the selected filters."""
    cat = L.mbx_catalog().copy()
    cat["linked_filters"] = cat["linked_filters"].fillna("")
    mask = cat["linked_filters"].apply(lambda s: bool(set(s.split(";")) & set(filters)))
    return cat[mask]["Metabolite"].tolist()


# ================================================================ OVERVIEW
if page == "Overview":
    st.title("Ulcerative Colitis Multiomics Atlas")
    st.markdown("""
An integrated atlas linking the **intestinal metabolome** to a curated panel of
**epithelial transporter / barrier genes** in ulcerative colitis (UC), across seven
independent public cohorts. Use the **transporter filters** in the sidebar to narrow
every panel to specific proteins and their linked metabolites.
""")
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Transporters", len(ALL_FILTERS))
    c2.metric("Transcriptomic cohorts", 7)
    c3.metric("Panel metabolites (HMP2)", L.mbx_catalog().shape[0])
    c4.metric("Paired subjects (tx+MBX)", int(L.provenance()["statistics"]["n_paired_subjects"]))

    st.subheader("Transporter / barrier panel")
    pv = PANEL[["filter", "symbol", "entrez", "axis"]].copy()
    pv["metabolite axis"] = PANEL["metabolite_link"].apply(lambda x: ", ".join(x))
    st.dataframe(pv[pv["filter"].isin(sel)], use_container_width=True, hide_index=True)

    st.subheader("Key findings (real data, FDR-controlled)")
    st.markdown("""
- **Coordinated transporter down-regulation in active UC** — DRA, MDR1, NHE3, CFTR, PAT1,
  ASBT and SERT are all significantly reduced in active-UC mucosa; replicated in
  **GSE75214** and **GSE87466**. **MUC2** mRNA is the exception (unchanged/slightly up).
- **The loss is most pronounced in inflamed mucosa** — pooled across 3 cohorts with uninflamed
  mucosa from UC patients (GSE38713, GSE9452, GSE11223), no transporter differs from control,
  although MDR1 is reduced if GSE11223 is omitted; inflamed vs uninflamed mucosa reproduces the
  deficit. In isolated colonocytes (GSE13367) MDR1, ASBT and SERT fall as much as in whole
  biopsies → epithelium-intrinsic. See **Uninflamed mucosa**.
- **HMP2 colonic biopsies** (participant level, 25 UC vs 22 non-IBD): DRA, PAT1, MDR1 and CFTR reduced.
- **Stool metabolome (UC vs non-IBD, participant level, 30 vs 26):** caproate depleted and
  5-hydroxytryptophan and p-hydroxyphenylacetate increased after FDR; other SCFAs, bile acids and
  indole-3-propionate show nominal or no differences.
- **Transporter ↔ metabolite links:** no correlation passes FDR across all 90 paired participants
  (DRA–caproate ρ=0.17, n.s.). Within UC (n=25), SERT–tryptophan and MDR1–lithocholate pass FDR —
  exploratory, needing replication.
""")
    st.info("All numbers derive from downloaded public data — no values are simulated. "
            "See **Data & provenance** for accessions and checksums.")

# ================================================================ EXPRESSION
elif page == "Transporter expression":
    st.title("Transporter expression in UC")
    de = L.de_all()
    de = de[de["filter"].isin(sel)]

    st.subheader("Differential expression — UC vs control (log2 fold-change)")
    main = de[de.comparison.isin(["UC_active vs control", "UC vs nonIBD"])].copy()
    fig = px.bar(main, x="log2FC", y="gene", color="cohort", barmode="group",
                 orientation="h", hover_data=["comparison", "cohens_d", "q_mwu", "n_case", "n_ctrl"],
                 labels={"log2FC": "log2 fold-change (UC vs control)", "gene": ""})
    fig.add_vline(x=0, line_dash="dash", line_color="grey")
    st.plotly_chart(fig, use_container_width=True)
    st.caption("Negative = down-regulated in UC. Bars are per cohort; hover for effect size and FDR q "
               "(Benjamini–Hochberg, Mann–Whitney). HMP2: colonic biopsies only, one median per participant.")

    st.subheader("Full differential-expression table")
    st.dataframe(main[["cohort", "filter", "gene", "comparison", "n_case", "n_ctrl",
                       "log2FC", "cohens_d", "p_mwu", "q_mwu"]].sort_values(["filter", "cohort"]),
                 use_container_width=True, hide_index=True)

    st.subheader("Activity gradient (GSE75214 colon: control → inactive → active UC)")
    g = L.gse75214_expr()
    g = g[g.tissue == "colon"]
    order = ["control", "UC_inactive", "UC_active"]
    gsel = st.selectbox("Gene", sel_syms, format_func=lambda s: f"{S2F[s]} ({s})")
    sub = g[g.group.isin(order)][[gsel, "group"]].dropna()
    fig2 = px.box(sub, x="group", y=gsel, points="all", category_orders={"group": order},
                  color="group", labels={gsel: f"{gsel} log2 expression"})
    st.plotly_chart(fig2, use_container_width=True)
    tr = L.trend(); tr = tr[tr.gene == gsel].iloc[0]
    st.caption(f"Linear activity trend: slope/step = {tr.slope_per_step:.3f}, "
               f"p_trend = {tr.p_trend:.2e}, q = {tr.q_trend:.2e} (control=0, inactive=1, active=2).")

# ================================================================ UNINFLAMED MUCOSA
elif page == "Uninflamed mucosa":
    STATE_ORDER = ["control", "UC_quiescent", "UC_uninflamed", "UC_inflamed"]
    STATE_COL = {"control": "#7fb3d5", "UC_quiescent": "#f5b041",
                 "UC_uninflamed": "#45b39d", "UC_inflamed": "#c0392b"}
    st.title("Uninflamed vs inflamed UC mucosa")
    st.markdown("""
Is transporter loss a **colon-wide field defect** in UC, or confined to **inflamed** tissue?
Four additional GEO cohorts sample mucosa from UC patients by inflammation status.
""")
    with st.expander("Group definitions and cohorts", expanded=False):
        st.markdown("""
| Group | Meaning | Cohorts |
|---|---|---|
| `control` | non-IBD / non-inflammatory control mucosa | all |
| `UC_uninflamed` | **uninflamed (non-involved) region** of UC patients' colon | GSE38713 (non-involved, active UC), GSE9452 (no macroscopic inflammation), GSE11223 (uninflamed sites) |
| `UC_inflamed` | inflamed (involved) mucosa, active UC | GSE38713, GSE9452, GSE11223, GSE13367, + GSE75214/GSE87466 active |
| `UC_quiescent` | UC in remission — different patients, not a different region | GSE38713 (remission), GSE13367 ("non-inflamed" = quiescent per authors), + GSE75214 inactive |

**GSE13367** profiles whole biopsies *and* isolated colonocytes from the same patients, which separates
epithelial down-regulation from dilution by inflammatory infiltrate. **GSE11223** has several biopsies per
patient across colonic sites; it is analysed per patient (DE/meta) and with a location-adjusted mixed model.
Effect sizes are Hedges g (scale-free across Affymetrix and Agilent platforms).
""")

    # --- pooled meta-analysis forest
    meta = L.mucosal_meta()
    meta = meta[meta["filter"].isin(sel)]
    contrasts = st.multiselect(
        "Contrasts", meta.contrast.unique().tolist(),
        default=["UC_quiescent vs control", "UC_uninflamed vs control", "UC_inflamed vs control"])
    m = meta[meta.contrast.isin(contrasts)].copy()
    st.subheader("Random-effects meta-analysis (pooled Hedges g, 95% CI)")
    fig = go.Figure()
    ccol = {"UC_quiescent vs control": STATE_COL["UC_quiescent"],
            "UC_uninflamed vs control": STATE_COL["UC_uninflamed"],
            "UC_inflamed vs control": STATE_COL["UC_inflamed"],
            "UC_inflamed vs UC_uninflamed": "#6c3483"}
    for ct in contrasts:
        d = m[m.contrast == ct]
        fig.add_trace(go.Scatter(
            x=d.pooled_g, y=d["filter"], mode="markers", name=f"{ct} (k={int(d.k.max())})",
            marker=dict(size=10, color=ccol.get(ct, "#555")),
            error_x=dict(type="data", symmetric=False, array=d.ci_high - d.pooled_g,
                         arrayminus=d.pooled_g - d.ci_low),
            customdata=np.stack([d.q, d.I2, d.cohorts, d.n_case_total, d.n_ctrl_total], axis=-1),
            hovertemplate="%{y}: g=%{x:.2f}<br>q=%{customdata[0]:.3g}  I²=%{customdata[1]:.2f}"
                          "<br>n=%{customdata[3]} vs %{customdata[4]}<br>%{customdata[2]}<extra></extra>"))
    fig.add_vline(x=0, line_dash="dash", line_color="grey")
    fig.update_layout(scattermode="group", height=120 + 55 * len(sel),
                      xaxis_title="Pooled Hedges g (negative = lower than reference)",
                      yaxis=dict(categoryorder="array", categoryarray=[f for f in ALL_FILTERS if f in sel][::-1]),
                      legend=dict(orientation="h", y=-0.2))
    st.plotly_chart(fig, use_container_width=True)
    st.dataframe(m[["contrast", "filter", "gene", "k", "n_case_total", "n_ctrl_total", "pooled_g",
                    "ci_low", "ci_high", "q", "I2", "n_cohorts_down", "cohorts"]]
                 .sort_values(["filter", "contrast"]).round(3),
                 use_container_width=True, hide_index=True)
    share = meta[meta.contrast == "UC_uninflamed vs control"][["filter", "uninflamed_share_of_inflamed_effect"]]
    st.caption("Share of the inflamed-mucosa effect already present in uninflamed mucosa (pooled g ratio): "
               + ", ".join(f"{r['filter']} {r.uninflamed_share_of_inflamed_effect:.0%}" for _, r in share.iterrows())
               + ". Near zero = inflammation-dependent; near 100% = field defect.")

    # --- per-cohort explorer
    st.subheader("Per-cohort expression")
    ex = L.mucosal_expr()
    c1, c2 = st.columns(2)
    cohort = c1.selectbox("Cohort", ["GSE38713", "GSE9452", "GSE11223", "GSE13367_biopsy",
                                     "GSE13367_colonocytes"])
    gsel = c2.selectbox("Gene", sel_syms, format_func=lambda s: f"{S2F[s]} ({s})", key="mucosal_gene")
    sub = ex[ex.cohort == cohort][[gsel, "group", "location", "patient"]].dropna(subset=[gsel])
    order = [s for s in STATE_ORDER if s in set(sub.group)]
    fig2 = px.box(sub, x="group", y=gsel, color="group", points="all",
                  category_orders={"group": order}, color_discrete_map=STATE_COL,
                  hover_data=["location", "patient"],
                  labels={gsel: f"{gsel} ({ex[ex.cohort == cohort].value_scale.iloc[0]})", "group": ""})
    fig2.update_layout(showlegend=False)
    st.plotly_chart(fig2, use_container_width=True)
    dd = L.mucosal_de()
    dd = dd[(dd.cohort == cohort) & (dd.gene == gsel)]
    st.dataframe(dd[["contrast", "n_case", "n_ctrl", "log2FC", "hedges_g", "p_mwu", "q_mwu"]].round(4),
                 use_container_width=True, hide_index=True)
    if cohort == "GSE11223":
        st.caption("Points are individual biopsies (several per patient); the DE table above uses one mean "
                   "per patient per group. Values are log2 ratios vs a common universal reference.")

    # --- GSE11223 within-patient
    st.subheader("GSE11223 — within-patient, location-adjusted")
    w = L.gse11223_within()
    w = w[w["filter"].isin(sel)]
    st.dataframe(w[["filter", "gene", "model", "contrast", "estimate_log2FC", "ci_low", "ci_high", "p", "q",
                    "n_patients"]].round(4), use_container_width=True, hide_index=True)
    st.caption("Mixed model: gene ~ group + anatomic location + (1|patient), REML. Paired Wilcoxon uses the "
               "UC patients biopsied at both an inflamed and an uninflamed site.")

    # --- biopsy vs colonocytes
    st.subheader("Epithelium-intrinsic? Whole biopsy vs isolated colonocytes (GSE13367)")
    bc = L.mucosal_de()
    bc = bc[bc.cohort.str.startswith("GSE13367") & (bc["filter"].isin(sel))]
    bct = st.radio("Contrast", ["UC_inflamed vs control", "UC_quiescent vs control"], horizontal=True)
    bc = bc[bc.contrast == bct].copy()
    bc["sample type"] = bc.cohort.str.replace("GSE13367_", "")
    fig3 = px.bar(bc, x="hedges_g", y="filter", color="sample type", barmode="group", orientation="h",
                  color_discrete_map={"biopsy": "#7f8c8d", "colonocytes": "#c0392b"},
                  hover_data=["log2FC", "q_mwu", "n_case", "n_ctrl"],
                  labels={"hedges_g": f"Hedges g ({bct})", "filter": ""})
    fig3.add_vline(x=0, line_dash="dash", line_color="grey")
    st.plotly_chart(fig3, use_container_width=True)
    st.caption("Same patients, same biopsies: a comparable drop in colonocytes means the epithelium itself "
               "down-regulates the transporter; a drop only in whole biopsy suggests dilution by infiltrate.")

# ================================================================ METABOLOME
elif page == "Stool metabolome":
    st.title("Stool metabolome (HMP2/iHMP) — UC vs non-IBD")
    mets = linked_metabolites(sel)
    da = L.metab_da()
    da = da[da.metabolite.isin(mets)] if mets else da
    st.caption(f"Showing {len(mets)} metabolites linked to the selected transporters "
               f"({', '.join(sel)}).")

    st.subheader("Differential abundance (log10 fold-change, UC vs non-IBD)")
    d = da.copy().sort_values("log10FC_UC_vs_nonIBD")
    d["direction"] = np.where(d.log10FC_UC_vs_nonIBD > 0, "up in UC", "down in UC")
    fig = px.bar(d, x="log10FC_UC_vs_nonIBD", y="metabolite", color="direction",
                 orientation="h", hover_data=["cohens_d", "q_mwu", "linked_filters", "pathways"],
                 color_discrete_map={"up in UC": "#c0392b", "down in UC": "#2471a3"})
    fig.add_vline(x=0, line_dash="dash", line_color="grey")
    fig.update_layout(height=max(350, 22 * len(d)))
    st.plotly_chart(fig, use_container_width=True)

    st.caption("Participant level: each participant's stool specimens are summarised as a median "
               "before testing (repeated specimens are not independent).")
    st.subheader("Distribution by diagnosis (one point per participant)")
    mb = L.subject_mbx()
    msel = st.selectbox("Metabolite", d.metabolite.tolist())
    sub = mb[[msel, "diagnosis"]].dropna()
    sub = sub[sub.diagnosis.isin(["UC", "nonIBD", "CD"])].copy()
    sub["log10_abundance"] = np.log10(sub[msel] + 1)
    fig2 = px.box(sub, x="diagnosis", y="log10_abundance", color="diagnosis",
                  points="outliers", category_orders={"diagnosis": ["nonIBD", "UC", "CD"]})
    st.plotly_chart(fig2, use_container_width=True)
    st.dataframe(da[["metabolite", "pathways", "linked_filters", "n_UC", "n_nonIBD",
                     "log10FC_UC_vs_nonIBD", "cohens_d", "q_mwu"]],
                 use_container_width=True, hide_index=True)

# ================================================================ INTEGRATION
elif page == "Metabolite–gene integration":
    st.title("Per-subject metabolite ↔ transporter-gene integration")
    st.caption("HMP2/iHMP: colonic-biopsy host transcriptome vs stool metabolome in the same "
               "participants, each summarised as a participant median. Spearman ρ; global q = BH across "
               "all pairs, q_linked = BH within pairs linked by the panel mapping (not pre-registered). "
               "No pair passes FDR across all participants.")
    corr = L.corr()
    subset = st.radio("Participant set", ["all_subjects", "UC_only", "all_subjects_time_matched"],
                      horizontal=True,
                      format_func={"all_subjects": "All (n=90)", "UC_only": "UC only (n=25)",
                                   "all_subjects_time_matched": "Stool ±4 wk of biopsy (n=79)"}.get)
    cc = corr[(corr.subset == subset) & (corr["filter"].isin(sel))].copy()
    mets = linked_metabolites(sel)

    view = st.radio("View", ["A-priori linked pairs only", "All pairs (heatmap)"], horizontal=True)
    if view == "A-priori linked pairs only":
        c2 = cc[cc.biologically_linked == True].sort_values("p")
        st.subheader("Confirmatory (biologically-linked) correlations")
        fig = px.scatter(c2, x="spearman_rho", y="metabolite", color="filter",
                         size=-np.log10(c2.p.clip(lower=1e-6)), hover_data=["gene", "n", "p", "q_linked"],
                         labels={"spearman_rho": "Spearman ρ"})
        fig.add_vline(x=0, line_dash="dash", line_color="grey")
        st.plotly_chart(fig, use_container_width=True)
        st.dataframe(c2[["filter", "gene", "metabolite", "n", "spearman_rho", "p", "q_global", "q_linked"]],
                     use_container_width=True, hide_index=True)
    else:
        piv = cc.pivot_table(index="gene", columns="metabolite", values="spearman_rho")
        if mets:
            piv = piv[[m for m in mets if m in piv.columns]]
        fig = px.imshow(piv, color_continuous_scale="RdBu_r", zmin=-0.5, zmax=0.5,
                        aspect="auto", labels=dict(color="Spearman ρ"))
        fig.update_layout(height=max(300, 40 * piv.shape[0]))
        st.plotly_chart(fig, use_container_width=True)

    st.subheader("Scatter — pick a transporter and metabolite")
    c1, c2 = st.columns(2)
    g = c1.selectbox("Transporter gene", sel_syms, format_func=lambda s: f"{S2F[s]} ({s})")
    sm = L.subject_mbx_tm() if subset == "all_subjects_time_matched" else L.subject_mbx()
    mm = c2.selectbox("Metabolite", mets or sm.columns.drop(["diagnosis", "n_specimens"], errors="ignore").tolist())
    sh = L.subject_htx()
    idx = sorted(set(sh.index) & set(sm.index))
    df = pd.DataFrame({"gene": sh.loc[idx, g], "metab": sm.loc[idx, mm],
                       "diagnosis": sm.loc[idx, "diagnosis"]}).dropna()
    if subset == "UC_only":
        df = df[df.diagnosis == "UC"]
    if df.shape[0] >= 5:
        rho, p = stats.spearmanr(df.gene, df["metab"])
        fig = px.scatter(df, x="gene", y="metab", color="diagnosis", trendline="ols",
                         labels={"gene": f"{g} (log2 CPM, colonic biopsy, participant median)",
                                 "metab": f"{mm} (stool, participant median)"})
        st.plotly_chart(fig, use_container_width=True)
        st.caption(f"n={df.shape[0]} subjects — Spearman ρ={rho:.3f}, p={p:.3g}")

# ================================================================ PROVENANCE
elif page == "Data & provenance":
    st.title("Data & provenance")
    st.markdown("""
Every table is reproducible from `scripts/` (numbered 00–10). No values are simulated.
""")
    prov = L.provenance()
    for k, v in prov.items():
        with st.expander(k):
            st.json(v)
    st.subheader("Download result tables")
    for name, df in [("Transporter DE (all cohorts)", L.de_all()),
                     ("Metabolite DA (UC vs nonIBD)", L.metab_da()),
                     ("Metabolite–gene correlations", L.corr()),
                     ("Activity trend (GSE75214)", L.trend()),
                     ("Mucosal state DE (per cohort)", L.mucosal_de()),
                     ("Mucosal state meta-analysis", L.mucosal_meta()),
                     ("GSE11223 within-patient models", L.gse11223_within())]:
        st.download_button(f"⬇ {name}.csv", df.to_csv(index=False),
                           file_name=name.replace(" ", "_") + ".csv", mime="text/csv")
