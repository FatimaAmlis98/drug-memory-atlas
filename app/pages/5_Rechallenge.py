import streamlit as st
import ui

from data import download, read_csv

ui.setup("Rechallenge", ":material/replay:")
ui.page_header("Rechallenge", eyebrow="Results · second exposure")

st.info(
    "Rechallenge analysis of gene expression is unavailable: no dataset in this project contains RNA measured "
    "after a verified second exposure to the same drug following a documented withdrawal period."
)
ui.section("What is available")
ui.findings(
    [
        (
            "Clone-level composition after a same-drug second exposure",
            "GSE253739, cisplatin → cisplatin. Cisplatin rounds are 3 days of drug followed by about 25 days "
            "drug-free. The measured outcome is how each clone's frequency changes, not viability. It is compared "
            "with switching to a different second drug.",
        ),
        (
            "Phenotypic rechallenge",
            "GSE145356. The authors report that regrowth tumours re-implanted and re-treated with CPT-11 remained "
            "sensitive. There is no RNA for the rechallenge.",
        ),
    ]
)
conc = read_csv("statistical_results/GSE253739/clone_fate_concordance.csv")
fates = read_csv("statistical_results/GSE253739/clone_fates.csv.gz")
if conc is None:
    st.warning("GSE253739 clone-fate results are not available yet (scripts/run_gse253739_sequential.py).")
    st.stop()
ui.section("Do clones respond alike to different second treatments?")
st.markdown(
    "Spearman correlation of clone log2 enrichment (round 2 vs round 1) between pairs of second drugs, "
    "for the same first drug."
)
ui.metric_cards(
    [
        ui.Metric(
            f"After {r['first']}: {r.second_a} vs {r.second_b}",
            ui.fmt(r.rho_split),
            "ρ",
            f"interval {ui.fmt(r.rho_split_low)} to {ui.fmt(r.rho_split_high)} · {int(r.n_clones)} clones",
        )
        for _, r in conc.iterrows()
    ]
)
st.write("")
st.dataframe(conc, use_container_width=True, hide_index=True)
download(conc, "clone_fate_concordance.csv")
if fates is not None:
    ui.section("Clone fates", "Per clone, by first treatment")
    first = st.selectbox("First treatment", sorted(fates["first"].unique()))
    st.dataframe(fates[fates["first"] == first], use_container_width=True, hide_index=True)
ui.callout("n = 1 sample per condition; composition only; same lab and cell line as GSE279162.", title="Limits")
