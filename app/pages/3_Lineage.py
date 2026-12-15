import plotly.express as px
import streamlit as st
import ui

from data import COLORS, download, nice_drug, read_csv

ui.setup("Lineage", ":material/account_tree:")
ui.page_header("Clonal selection vs within-lineage change", eyebrow="Results · lineage decomposition")
ui.callout(
    "The post-treatment shift in each gene's mean expression is split into **selection** (clone frequencies "
    "changed; clone states as before treatment), **within-lineage** (the same clones changed state) and a "
    "**remainder** (clones seen in only one condition). Shares are of the gene-wide shift vector.",
    title="How to read this page",
    kind="note",
)

sources = {
    "Melanoma GSE279162 (vs untreated)": "statistical_results/GSE279162/decomposition_summary.csv",
    "CRC organoid MSS Exp 1": "statistical_results/Oliveira2025/decomposition_summary.csv",
    "Melanoma GSE253739 (round 1 → round 2)": "statistical_results/GSE253739/decomposition_summary.csv",
}
choice = st.segmented_control("Dataset", list(sources), default=list(sources)[0], required=True)
d = read_csv(sources[choice])
if d is None:
    st.warning(f"Not available yet: reports/{sources[choice]} has not been produced by the pipeline.")
    st.stop()
if "comparison" in d and "drug" in d:
    d["label"] = d.drug.map(nice_drug) + " · " + d.comparison
elif "comparison" in d:
    d["label"] = d.comparison
else:
    d["label"] = d["first"] + " → " + d["second"]
real = d[~d.label.astype(str).str.contains("NEGATIVE_CONTROL", case=False)]  # summary cards skip controls
ui.metric_cards(
    [
        ui.Metric("Comparisons", str(len(real)), note=f"{choice}, excluding negative controls"),
        ui.Metric(
            "Largest selection share",
            ui.fmt(real.share_selection.max()),
            note=f"at {real.loc[real.share_selection.idxmax(), 'label']}",
            color=COLORS[0],
        ),
        ui.Metric(
            "Median within-lineage share",
            ui.fmt(real.share_within_lineage.median()),
            note="Same clones, changed state",
            color=COLORS[1],
        ),
        ui.Metric(
            "Median remainder",
            ui.fmt(real.share_remainder.median()),
            note="Clones seen in one condition only",
            color=COLORS[2],
        ),
    ]
)
ui.section("Share of the expression shift", "Selection · within-lineage · remainder")
long = d.melt(
    id_vars="label",
    value_vars=["share_selection", "share_within_lineage", "share_remainder"],
    var_name="component",
    value_name="share",
)
long["component"] = long.component.str.replace("share_", "").str.replace("_", "-")
fig = px.bar(
    long,
    x="share",
    y="label",
    color="component",
    orientation="h",
    barmode="relative",
    color_discrete_sequence=COLORS,
    height=32 * len(d) + 160,
)
fig.update_layout(yaxis_title=None, legend=dict(orientation="h", y=-0.15), margin=dict(l=10, r=10, t=10, b=10))
fig.add_vline(x=0, line_color="rgba(137, 135, 129, 0.6)", line_dash="dot")
chart, table = st.tabs(["Chart", "Table"])
chart.plotly_chart(fig, use_container_width=True)
table.dataframe(d, use_container_width=True, hide_index=True)
with table:
    download(d, "decomposition_summary.csv")

div_src = sources[choice].replace("decomposition_summary", "clone_diversity")
div = read_csv(div_src)
if div is not None:
    ui.section("Clone diversity per sample")
    st.dataframe(div, use_container_width=True, hide_index=True)
ui.callout(
    "n = 1 sample per condition; intervals reflect dependence on dominant clones, not biological "
    "replication; no time-matched untreated control; noise is attributed to the within-lineage term (see the "
    "negative control). In the organoid Experiment 2 cohorts clone complexity is too low for this decomposition.",
    title="Limits",
)
