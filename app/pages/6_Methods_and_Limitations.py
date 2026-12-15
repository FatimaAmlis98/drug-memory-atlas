import streamlit as st
import ui

from data import ROOT

ui.setup("Methods and limitations", ":material/menu_book:")
ui.page_header(
    "Methods, decisions and limitations",
    "The methodology, the log of analysis decisions referred to throughout the app (D1, D2, …) and the "
    "current project status, rendered from the repository.",
    eyebrow="Reference",
)
for name, rel in [
    ("Methodology", "docs/methodology.md"),
    ("Analysis decisions", "docs/analysis_decisions.md"),
    ("Project status", "PROJECT_STATUS.md"),
]:
    p = ROOT / rel
    with st.expander(name, expanded=name == "Methodology"):
        st.markdown(p.read_text() if p.exists() else f"`{rel}` not found.")
