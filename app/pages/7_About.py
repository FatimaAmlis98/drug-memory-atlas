import streamlit as st
import ui

ui.setup("About", ":material/info:")
ui.page_header(
    "About this project",
    "**Drug Memory Atlas** asks whether treatment-induced cancer cell states persist after the drug is removed, "
    "and whether post-treatment shifts reflect **clonal selection** or **within-lineage state change**. It "
    "re-analyses public longitudinal cancer data (bulk RNA-seq, single-cell RNA-seq and lineage barcodes) with one "
    "pipeline, one set of definitions and an explicit evidence scale (E0–E5).",
    eyebrow="Reference",
)

ui.section("What this app shows")
st.markdown(
    "Every value is read from result files written by the reproducible Snakemake pipeline and committed to the "
    "repository. The app does not recompute anything, and it says so when an analysis is unavailable."
)
ui.link_cards(
    [
        ("Data Explorer", "The audited datasets and why each was included or excluded", "Data_Explorer"),
        (
            "Persistence",
            "Share of the on-treatment signature still present after the drug-free interval",
            "Persistence",
        ),
        ("Lineage", "Decomposition of expression shifts into clonal selection and within-lineage change", "Lineage"),
        ("Pathways", "Hallmark pathway calls after correction for global expression shifts", "Pathways"),
        ("Rechallenge", "Clone-level response to a second drug exposure", "Rechallenge"),
        ("Methods and Limitations", "Methodology, analysis-decision log and project status", "Methods_and_Limitations"),
    ]
)

c1, c2 = st.columns(2, gap="medium")
with c1.container(border=True):
    st.markdown(
        """
#### Data
GEO GSE145356 (colorectal PDX; Rehman et al. 2021), GEO GSE279162 and GSE253739 (WM989 melanoma;
Schaff et al.), Zenodo 11058999 (colorectal organoids; Oliveira et al. 2025) and MSigDB Hallmark 2024.1.
Please cite the original studies when using these results.
"""
    )
with c2.container(border=True):
    st.markdown(
        """
#### Reproducibility
The code, the Snakemake workflow, the locked environment (`uv.lock`), tests and every result table are in the
[GitHub repository](https://github.com/FatimaAmlis98/drug-memory-atlas). Each analysis stage records its
parameters, and every downloaded or derived file is logged with its source and SHA-256 checksum.
"""
    )
with c1.container(border=True):
    st.markdown(
        """
#### Citation and licence
Cite the software with the metadata in
[`CITATION.cff`](https://github.com/FatimaAmlis98/drug-memory-atlas/blob/main/CITATION.cff).
The code is released under the MIT License.
"""
    )
with c2.container(border=True):
    st.markdown(
        """
#### Author
Fatima Amlis ([GitHub](https://github.com/FatimaAmlis98)).
"""
    )
