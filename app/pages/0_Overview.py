"""Home page: research question, key findings, evidence scale and main limitations."""

import streamlit as st
import ui

from data import read_csv, read_json

ui.setup("Drug Memory Atlas")

ui.hero(
    "Drug Memory Atlas",
    "Evidence-graded re-analysis of persistent and reversible cancer cell states after treatment. "
    "In public longitudinal cancer data, how much of a treatment-associated transcriptional state is still "
    "present after a documented drug-free interval? And where lineage barcodes exist, is the post-treatment "
    "shift explained by **clonal selection** or by **within-lineage state change**?",
    eyebrow="Research atlas · public data re-analysis",
    pills=[
        "Bulk RNA-seq",
        "Single-cell RNA-seq",
        "Lineage barcodes",
        "Evidence scale E0–E5",
        ("GitHub ↗", ui.REPO_URL),
    ],
)

manifest = read_csv("data_audit/dataset_manifest.csv")
if manifest is not None:
    tiers = manifest.inclusion_tier.astype(str)
    analysed = tiers.str.contains("Tier 1|Tier 2|Tier 3")
    ui.metric_cards(
        [
            ui.Metric("Datasets audited", str(len(manifest)), note="Longitudinal public cancer datasets"),
            ui.Metric(
                "Verified drug-free interval",
                str(int(analysed.sum())),
                note="Datasets that enter the analysis",
                color="var(--dma-blue)",
            ),
            ui.Metric(
                "Cancer types analysed",
                str(manifest.loc[analysed, "cancer_type"].nunique()),
                note="Among the analysed datasets",
                color="var(--dma-green)",
            ),
            ui.Metric(
                "Same-drug rechallenge RNA",
                "0",
                note="No dataset measures RNA after re-exposure",
                color="var(--dma-orange)",
            ),
        ]
    )
else:
    st.warning("Dataset manifest not found (reports/data_audit/dataset_manifest.csv).")

st.html(
    "<p class='dma-metric-note' style='margin-top:.9rem'>Every value in this app is read from files written by "
    "the reproducible pipeline (<code>reports/statistical_results/</code>). Nothing is recomputed or typed in "
    "here.</p>"
)

ui.section("Key findings")
ui.findings(
    [
        (
            "Public evidence is thin",
            "Of 10 audited longitudinal datasets, 3 have a verified drug-free interval, only 1 (a colorectal PDX) "
            "has biological replicates, and none has RNA after a same-drug rechallenge.",
        ),
        (
            "Persistence depends on drug and model",
            "In the colorectal PDX, **0.14** of the irinotecan signature remains after regrowth (95% CI 0.01–0.29, "
            "against the time-matched vehicle). In colorectal organoids, persistence ranges from about 0 to about 0.9.",
        ),
        (
            "State change dominates selection",
            "Strong clonal selection coexists with expression shifts that are mostly within-lineage (selection "
            "share at most 0.27; CoCl2 0.53).",
        ),
        (
            "No pathway persists across studies",
            "No pathway persists across independent studies once a global, expression-dependent shift is corrected.",
        ),
    ]
)

ui.section("Explore the results")
ui.link_cards(
    [
        (
            "Persistence",
            "Share of the on-treatment signature still present after the drug-free interval.",
            "Persistence",
        ),
        ("Lineage", "Clonal selection versus within-lineage change in each post-treatment shift.", "Lineage"),
        ("Pathways", "Hallmark pathway calls after correction for global expression shifts.", "Pathways"),
        ("Data Explorer", "The audited datasets and why each was included or excluded.", "Data_Explorer"),
        ("Rechallenge", "Clone-level response to a second drug exposure.", "Rechallenge"),
        ("About", "Project background, data sources, citation and licence.", "About"),
    ]
)

ui.section("Evidence levels used throughout", "Project-specific framework, not a validated standard")
ui.evidence_ladder(
    [
        ("E0", "Insufficient data or metadata"),
        ("E1", "Treatment-associated change only"),
        ("E2", "Still detectable after a documented drug-free interval"),
        ("E3", "E2 with ≥ 2 biological replicates per group, FDR control and a reference"),
        ("E4", "Persistent in ≥ 2 independent groups, **same direction**, ≥ 1 at E3"),
        ("E5", "E4 plus lineage or rechallenge support"),
    ],
    footnote="None of these levels implies epigenetic memory or causality.",
)

ui.section("Main limitations")
ui.callout(
    "",
    title="Read the results with these limits in mind",
    bullets=[
        "The single-cell datasets have **one sample per condition**, so their results are exploratory (≤ E2).",
        "No study kept a **time-matched untreated control** through the drug-free interval; time in culture is "
        "not separated from persistence.",
        "Only one dataset (CRC PDX) has biological replicates, and its two contrasts come from different "
        "sequencing batches.",
        "Studies use different drugs; cross-study agreement is descriptive.",
        "No dataset measures RNA after a same-drug rechallenge.",
    ],
)
params = read_json("statistical_results/pathways/run_parameters.json")
if params is not None and not params.get("parameters", {}).get("expression_residualized"):
    st.error(
        "The pathway results on disk predate the expression-bias correction (decision D15) and are superseded. "
        "Re-run scripts/run_pathways.py."
    )
st.caption(f"Use the sidebar to move between pages. Source code and result files: {ui.REPO_URL}")
