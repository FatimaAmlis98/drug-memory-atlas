"""Drug Memory Atlas: research app home page.  Run with:  streamlit run app/Home.py"""

import streamlit as st

from data import read_csv, read_json

REPO_URL = "https://github.com/FatimaAmlis98/drug-memory-atlas"
ABOUT = (
    "**Drug Memory Atlas** is an evidence-graded re-analysis of post-treatment cell-state persistence "
    f"in public cancer data. Code, results and methods: {REPO_URL}"
)

st.set_page_config(
    page_title="Drug Memory Atlas",
    layout="wide",
    menu_items={"About": ABOUT, "Report a bug": f"{REPO_URL}/issues"},
)
st.title("Drug Memory Atlas")
st.caption("Evidence-graded re-analysis of persistent and reversible cancer cell states after treatment")

st.markdown(
    """
**Research question.** In public longitudinal cancer data, how much of a treatment-associated
transcriptional state is still present after a documented drug-free interval? And where lineage
barcodes exist, is the post-treatment shift explained by **clonal selection** or by
**within-lineage state change**?

Every value in this app is read from files written by the reproducible pipeline
(`reports/statistical_results/`). Nothing is recomputed or typed in here.
"""
)

st.subheader("Key findings")
st.markdown(
    """
1. **Public evidence is thin.** Of 10 audited longitudinal datasets, 3 have a verified drug-free interval,
   only 1 (a colorectal PDX) has biological replicates, and none has RNA after a same-drug rechallenge.
2. **Persistence depends on drug and model.** In the colorectal PDX, 0.14 of the irinotecan signature remains
   after regrowth (95% CI 0.01–0.29, against the time-matched vehicle). In colorectal organoids, persistence
   ranges from about 0 to about 0.9.
3. **State change dominates selection.** Strong clonal selection coexists with expression shifts that are
   mostly within-lineage (selection share at most 0.27; CoCl2 0.53).
4. **No pathway persists across independent studies** once a global, expression-dependent shift is corrected.

See the **Persistence**, **Lineage** and **Pathways** pages for the underlying estimates, and **About** for
the project background.
"""
)

manifest = read_csv("data_audit/dataset_manifest.csv")
c1, c2, c3, c4 = st.columns(4)
if manifest is not None:
    tiers = manifest.inclusion_tier.astype(str)
    analysed = tiers.str.contains("Tier 1|Tier 2|Tier 3")
    c1.metric("Datasets audited", len(manifest))
    c2.metric("With a verified drug-free interval", int(analysed.sum()))
    c3.metric("Cancer types analysed", manifest.loc[analysed, "cancer_type"].nunique())
    c4.metric("With same-drug rechallenge RNA data", 0)
else:
    st.warning("Dataset manifest not found (reports/data_audit/dataset_manifest.csv).")

st.subheader("Evidence levels used throughout")
st.markdown(
    """
| Level | Meaning (project-specific framework, not a validated standard) |
|---|---|
| E0 | Insufficient data or metadata |
| E1 | Treatment-associated change only |
| E2 | Still detectable after a documented drug-free interval |
| E3 | E2 with ≥ 2 biological replicates per group, FDR control and a reference |
| E4 | Persistent in ≥ 2 independent groups, **same direction**, ≥ 1 at E3 |
| E5 | E4 plus lineage or rechallenge support |

None of these levels implies epigenetic memory or causality.
"""
)

st.subheader("Main limitations")
st.markdown(
    """
- The single-cell datasets have **one sample per condition**, so their results are exploratory (≤ E2).
- No study kept a **time-matched untreated control** through the drug-free interval;
  time in culture is not separated from persistence.
- Only one dataset (CRC PDX) has biological replicates, and its two contrasts come from different sequencing batches.
- Studies use different drugs; cross-study agreement is descriptive.
- No dataset measures RNA after a same-drug rechallenge.
"""
)
params = read_json("statistical_results/pathways/run_parameters.json")
if params is not None and not params.get("parameters", {}).get("expression_residualized"):
    st.error(
        "The pathway results on disk predate the expression-bias correction (decision D15) and are superseded. "
        "Re-run scripts/run_pathways.py."
    )
st.caption(f"Use the sidebar to move between pages. Source code and result files: {REPO_URL}")
