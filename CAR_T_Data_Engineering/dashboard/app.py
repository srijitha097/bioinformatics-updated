"""Explore aggregate QC, expression embeddings and sample-local clone sizes."""
import json
import os
from pathlib import Path

import altair as alt
import pandas as pd
import streamlit as st

st.set_page_config(page_title="CAR-T single-cell QC", layout="wide")
st.title("CAR-T single-cell QC")
run = Path(os.environ.get("CART_RESULTS", "results/full/outputs"))
required = ("sample_qc.csv", "cells.parquet", "clonotypes.parquet", "metrics.json")
if any(not (run / name).is_file() for name in required):
    st.error(f"Analysis outputs are unavailable at {run}. Set CART_RESULTS to a completed output directory.")
    st.stop()


@st.cache_data
def read_data(folder, fingerprint):
    return (
        pd.read_csv(folder / "sample_qc.csv"),
        pd.read_parquet(folder / "cells.parquet",
                        columns=["sample_id", "leiden", "car_status", "umap_1", "umap_2", "tcr_matched"]),
        pd.read_parquet(folder / "clonotypes.parquet"),
    )


qc, cells, clones = read_data(run, tuple((run / name).stat().st_mtime_ns for name in required))
metrics = json.loads((run / "metrics.json").read_text())
st.caption(f"GEO GSE235760 · {metrics['samples']} sample pairs · {metrics['patients']} patients")
sample = st.selectbox("Sample", ["All samples", *qc.sample_id.tolist()])
if sample != "All samples":
    qc = qc[qc.sample_id == sample]
    cells = cells[cells.sample_id == sample]
    clones = clones[clones.sample_id == sample]
cols = st.columns(4)
for col, label, key in zip(cols, ("Deposited RNA cells", "Retained RNA cells", "RNA–TCR matched", "Sample-local clonotypes"),
                           ("rna_input_cells", "retained_cells", "tcr_matched_cells", "clonotypes")):
    col.metric(label, f"{qc[key].sum():,}")

qc_tab, umap_tab, clone_tab = st.tabs(["Sample QC", "UMAP", "Clonotypes"])
with qc_tab:
    st.bar_chart(qc.set_index("sample_id")[["rna_input_cells", "retained_cells", "tcr_matched_cells"]],
                 stack=False, horizontal=True)
    st.dataframe(qc, hide_index=True)
    st.download_button("Download sample QC CSV", qc.to_csv(index=False), "sample_qc.csv", "text/csv")
with umap_tab:
    label = st.selectbox("Color points by", ["leiden", "car_status", "tcr_matched"],
                         format_func={"leiden": "Leiden cluster", "car_status": "Deposited CAR fraction",
                                      "tcr_matched": "TCR barcode match"}.get)
    chart = alt.Chart(alt.Data(values=cells.to_dict("records"))).mark_circle(
        size=11, opacity=0.6
    ).encode(x=alt.X("umap_1:Q", title="UMAP 1"), y=alt.Y("umap_2:Q", title="UMAP 2"),
             color=alt.Color(f"{label}:N"), tooltip=["sample_id:N", "leiden:N", "tcr_matched:N"])
    st.altair_chart(chart, width="stretch")
with clone_tab:
    st.caption("Clone IDs are scoped to the sample. Expansion means at least two retained cells.")
    histogram = clones.cell_count.value_counts().sort_index().rename("clonotypes")
    st.bar_chart(histogram, x_label="Cells per clonotype", y_label="Clonotypes")
    st.dataframe(clones.nlargest(25, "cell_count"), hide_index=True)
