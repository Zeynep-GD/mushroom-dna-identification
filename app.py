"""Streamlit entry point for Mushroom DNA Identification."""

import streamlit as st

st.set_page_config(page_title="Mushroom DNA Identification")
st.title("Mushroom DNA Identification")
st.write(
    "A CENG461 Bioinformatics project on comparative ITS DNA sequence "
    "analysis and molecular identification of mushroom species."
)
st.info("This application is under development.")
st.warning(
    "This application is intended for academic molecular species identification. "
    "Never use it to decide whether a mushroom is safe to eat."
)
