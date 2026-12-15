"""Drug Memory Atlas: research app entry point.  Run with:  streamlit run app/Home.py

This file only sets up navigation; the home page content is in pages/0_Overview.py.
"""

import streamlit as st
import ui

ui.setup("Drug Memory Atlas")
st.logo(str(ui.ASSETS / "logo.svg"), icon_image=str(ui.ASSETS / "mark.svg"), size="large", link=ui.REPO_URL)

nav = st.navigation(
    {
        "": [
            st.Page("pages/0_Overview.py", title="Overview", icon=":material/space_dashboard:", default=True),
        ],
        "Results": [
            st.Page(
                "pages/1_Data_Explorer.py",
                title="Data Explorer",
                icon=":material/table_view:",
                url_path="Data_Explorer",
            ),
            st.Page("pages/2_Persistence.py", title="Persistence", icon=":material/history:", url_path="Persistence"),
            st.Page("pages/3_Lineage.py", title="Lineage", icon=":material/account_tree:", url_path="Lineage"),
            st.Page("pages/4_Pathways.py", title="Pathways", icon=":material/hub:", url_path="Pathways"),
            st.Page("pages/5_Rechallenge.py", title="Rechallenge", icon=":material/replay:", url_path="Rechallenge"),
        ],
        "Reference": [
            st.Page(
                "pages/6_Methods_and_Limitations.py",
                title="Methods and limitations",
                icon=":material/menu_book:",
                url_path="Methods_and_Limitations",
            ),
            st.Page("pages/7_About.py", title="About", icon=":material/info:", url_path="About"),
        ],
    }
)
ui.sidebar_footer()
nav.run()
