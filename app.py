"""Streamlit entry point for Mushroom DNA Identification."""

import streamlit as st

from src.ui import benchmark, genetic_analysis, identification

st.set_page_config(page_title="Mushroom DNA Identification", layout="wide")
st.sidebar.title("Mushroom DNA Identification")
st.sidebar.caption("CENG461 · Fungal ITS reference library")
pages = {
    "DNA Identification": identification.render,
    "Genetic Analysis": genetic_analysis.render,
    "Algorithm Comparison": benchmark.render,
}
page = st.sidebar.radio("Navigation", list(pages), key="page")
try:
    pages[page]()
except (OSError, ValueError, KeyError) as error:
    st.error(f"The saved data for this page could not be loaded. {error}")
