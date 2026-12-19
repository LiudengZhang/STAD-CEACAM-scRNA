#!/usr/bin/env python3
"""Recompute and draw Fig. 5A from the deposited MoMac DEG table."""
import os
from pathlib import Path
import subprocess
import sys

import gseapy as gp
import numpy as np
import pandas as pd

PANEL = Path(__file__).resolve().parent
ROOT = PANEL.parents[2]
PREP = Path(os.environ.get("STAD_PREPARED_INPUTS", ROOT / "02_Preparation_for_Panels"))
OUTPUT = PANEL / "data"


def main():
    if gp.__version__ != "1.1.5":
        raise RuntimeError("Fig. 5A requires gseapy==1.1.5")

    deg = pd.read_csv(PREP / "DEG/post/MoMac_mast_deg.csv")
    rank = (np.sign(deg.logfoldchanges) *
            -np.log10(deg.pvals.clip(lower=1e-300)))
    rank = rank.set_axis(deg.gene).sort_values(ascending=False)
    result = gp.prerank(
        rnk=rank,
        gene_sets=str(ROOT / "00_Reference/MSigDB_Hallmark_2020.gmt"),
        min_size=15, max_size=500, permutation_num=1000, seed=42,
        weight=1, threads=2, outdir=None,
    ).res2d

    name = "MoMac_mast_prerank_gsea.csv"
    expected = pd.read_csv(PREP / "GSEA" / name).set_index("Term").sort_index()
    observed = result.set_index("Term").sort_index()
    pd.testing.assert_index_equal(observed.index, expected.index)
    for column in ["ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"]:
        np.testing.assert_allclose(
            pd.to_numeric(observed[column]), pd.to_numeric(expected[column]),
            rtol=0, atol=1e-12, err_msg=column,
        )
    for column in ["Lead_genes", "Tag %", "Gene %"]:
        pd.testing.assert_series_equal(observed[column], expected[column])

    out = OUTPUT / "GSEA"
    out.mkdir(parents=True, exist_ok=True)
    result.to_csv(out / name, index=False)
    env = os.environ.copy()
    env["STAD_PREPARED_INPUTS"] = str(OUTPUT)
    subprocess.run(
        [sys.executable, str(PANEL / "create_panel_a_momac_enrichment.py")],
        env=env, check=True,
    )


if __name__ == "__main__":
    main()
