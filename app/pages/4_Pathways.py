import streamlit as st
import ui

from data import COLORS, download, read_csv, read_json, require

ui.setup("Pathways", ":material/hub:")
ui.page_header("Pathway-level persistence", eyebrow="Results · MSigDB Hallmark")

params = read_json("statistical_results/pathways/run_parameters.json")
if params is None:
    st.warning("Pathway results not found. Run scripts/run_pathways.py.")
    st.stop()
if not params.get("parameters", {}).get("expression_residualized"):
    st.error(
        "These pathway results predate the expression-bias correction (decision D15) and are superseded. "
        "They are hidden until scripts/run_pathways.py is re-run."
    )
    st.stop()

rel = "statistical_results/pathways/pathway_evidence_levels.csv"
ev = require(read_csv(rel), rel)
counts = ev.evidence_level.fillna("n/a").astype(str).value_counts()
tones = {"E1": COLORS[0], "E2": COLORS[1], "E3": COLORS[2]}
ui.metric_cards(
    [ui.Metric("Hallmark pathways", str(len(ev)), note="Tested in at least one study")]
    + [
        ui.Metric(f"At {lvl}", str(int(counts.get(lvl, 0))), note=note, color=tones.get(lvl, "var(--dma-red)"))
        for lvl, note in [
            ("E1", "Treatment-associated only"),
            ("E2", "Detectable after withdrawal"),
            ("E3", "Replicated, FDR-controlled"),
            ("E4", "Same direction across studies"),
        ]
    ]
)
ui.section("Evidence by pathway", "Filter by evidence level")
levels = st.multiselect(
    "Evidence level",
    sorted(ev.evidence_level.dropna().astype(str).unique()),
    default=[x for x in ["E4", "E5"] if x in set(ev.evidence_level)],
)
st.dataframe(ev[ev.evidence_level.isin(levels)] if levels else ev, use_container_width=True, hide_index=True)
download(ev, "pathway_evidence_levels.csv")

calls = read_csv("statistical_results/pathways/pathway_calls_matrix.csv")
if calls is not None:
    ui.section("Calls per study")
    st.dataframe(calls, use_container_width=True, hide_index=True)
ui.callout(
    "Rankings are residualised by expression before preranked GSEA, so a pathway is called only if it changes "
    "more than genes of similar expression (decision D15). E4 requires the same direction in independent studies "
    "(decision D12). Enrichment is not mechanism.",
    title="How these calls are made",
)
