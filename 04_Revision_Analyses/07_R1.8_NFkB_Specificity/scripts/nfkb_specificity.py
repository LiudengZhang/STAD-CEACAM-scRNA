"""TNFa/NF-kB Hallmark enrichment per cell type, its rank among all Hallmark
sets, and epithelial inflammatory cytokine expression by group.
"""

from pathlib import Path
import sys
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "00_Config"))
from paths import (ANALYSIS_PANELS, DEG_LIVE_GSEA_DIR,  # noqa: E402
                   EPITHELIAL_H5AD, MOMAC_H5AD, SOUND13_NFKB_CSV)

RECOMPUTE_GSEA = DEG_LIVE_GSEA_DIR

ADOPTED_GSEA = SOUND13_NFKB_CSV

warnings.filterwarnings("ignore")
sc.settings.verbosity = 0

OUT = Path(__file__).resolve().parents[1] / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
S9 = ANALYSIS_PANELS / "S9_Mechanism_Specificity"
PRIMARY, SENSITIVITY = "ttest", "mast"

SCALE, CM, DPI = 4, 1 / 2.54, 300
MIN_CELLS = 20
NFKB_TERM = "TNF-alpha Signaling via NF-kB"
CYTOKINES = ["IL1A", "IL1B", "IL6", "TNF", "CXCL8"]
LABELS = {"B_cells": "B cells", "DC_cells": "DC",
          "Endothelial_cells": "Endothelial", "Epithelial": "Epithelial",
          "Fibroblast": "Fibroblast", "Mast_cells": "Mast", "MoMac": "MoMac",
          "Neutrophils": "Neutrophils", "NK_cells": "NK",
          "Pericyte": "Pericyte", "Plasma_cells": "Plasma",
          "TCD4_cells": "CD4+ T", "TCD8_cells": "CD8+ T"}
COLOR_R, COLOR_NR = "#2166AC", "#B2182B"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
})


def _find_nfkb_term(terms):
    """The Hallmark term is spelled differently across GSEApy versions."""
    for t in terms:
        s = str(t).lower().replace("_", " ").replace("-", "")
        if "nf" in s and "kb" in s and ("tnf" in s or "tnfa" in s):
            return t
    return None


def load_gsea():
    """NES, nominal P, FDR and Hallmark rank for TNFa/NF-kB in each cell type, at"""
    rows = []
    for f in sorted(RECOMPUTE_GSEA.glob("*_hallmark.csv")):
        cell, phase, method = f.name[:-len("_hallmark.csv")].rsplit("_", 2)
        d = pd.read_csv(f)
        term = _find_nfkb_term(d["Term"])
        if term is None:
            continue
        d = d.sort_values("NES", ascending=False).reset_index(drop=True)
        d["rank"] = np.arange(1, len(d) + 1)
        r = d[d["Term"] == term].iloc[0]
        outranking = d[d["rank"] < r["rank"]]["Term"].tolist()
        rows.append(dict(
            method=method, phase=phase, cell_type=cell, term=term,
            nes=float(r["NES"]), nom_p=float(r["NOM p-val"]),
            fdr_q=float(r["FDR q-val"]), rank=int(r["rank"]), n_sets=len(d),
            sets_outranking_it="; ".join(outranking[:5]),
        ))
    if not rows:
        raise SystemExit(
            f"no Hallmark tables under {RECOMPUTE_GSEA}. They ship with "
            "the code and are not recomputed: module 12 is a `skip` row in "
            "DISPATCH.csv, because a 26-job MAST recompute would overwrite "
            "this preserved live lineage. A clone is missing them only if the "
            "negations for them were dropped from .gitignore.")
    return pd.DataFrame(rows)


def load_adopted():
    """ADOPTED_GSEA, in the same schema load_gsea() returns."""
    if not ADOPTED_GSEA.exists():
        raise SystemExit(
            f"the adopted NF-kB table is missing: {ADOPTED_GSEA} - it is "
            "written by 13_R1.8_Neutrophil_Rebuilt_Recompute")
    return pd.read_csv(ADOPTED_GSEA)


def sample_means(path, gene, phase, group_col):
    ad = sc.read_h5ad(path)
    ad = ad[ad.obs["Sample site"] == "Stomach"]
    ad = ad[ad.obs["Treatment phase"] == phase]
    ad = ad[ad.obs[group_col].isin(["Responsed", "No-response"])].copy()
    src = ad.raw if (ad.raw is not None and gene in ad.raw.var_names) else ad
    if gene not in src.var_names:
        return None, None
    i = list(src.var_names).index(gene)
    x = src.X[:, i]
    x = x.toarray().flatten() if hasattr(x, "toarray") else np.asarray(x).flatten()
    df = pd.DataFrame({"sample": ad.obs["sample"].astype(str).values,
                       "group": ad.obs[group_col].astype(str).values, "value": x})
    keep = df.groupby("sample").size()
    df = df[df["sample"].isin(keep[keep >= MIN_CELLS].index)]
    agg = df.groupby(["sample", "group"], observed=True)["value"].mean().reset_index()
    return (agg.loc[agg["group"] == "No-response", "value"].values,
            agg.loc[agg["group"] == "Responsed", "value"].values)


def main():
    g = load_gsea()
    g.to_csv(OUT / "nfkb_per_celltype.csv", index=False)

    spec = g[["method", "phase", "cell_type", "rank", "n_sets", "nes", "fdr_q",
              "sets_outranking_it"]].copy()
    spec.to_csv(OUT / "hallmark_specificity.csv", index=False)

    prim = g[g["method"] == PRIMARY]
    sens = g[g["method"] == SENSITIVITY]

    L = ["NF-kB SPECIFICITY AND THE EPITHELIAL COMPARTMENT - Reviewer 1 point R1.8",
         "=" * 96, ""]
    L.append(f"Hallmark term used: {g['term'].iloc[0]}")
    L.append("Primary test: Welch t-test on log1p CP10K from .raw, the same test")
    L.append("Fig. 5H reports. MAST is carried alongside as a sensitivity analysis.")
    L.append("")
    counts = {}
    for phase in ("pre", "post"):
        sub = prim[prim["phase"] == phase].sort_values("nes", ascending=False)
        n_pos = int((sub["nes"] > 0).sum())
        n_fdr25 = int(((sub["nes"] > 0) & (sub["fdr_q"] < 0.25)).sum())
        n_fdr05 = int(((sub["nes"] > 0) & (sub["fdr_q"] < 0.05)).sum())
        counts[phase] = (n_pos, len(sub), n_fdr25, n_fdr05)
        L.append(f"[{phase.upper()}-TREATMENT, non-responders vs responders]")
        L.append("-" * 96)
        L.append(f"  {'cell type':<22}{'NES':>8}{'nom P':>10}{'FDR q':>10}"
                 f"{'rank of 50':>12}")
        for _, r in sub.iterrows():
            L.append(f"  {r['cell_type']:<22}{r['nes']:>8.3f}{r['nom_p']:>10.4f}"
                     f"{r['fdr_q']:>10.4f}{r['rank']:>8} / {r['n_sets']}")
        L.append("")
        L.append(f"  Positive NES in {n_pos}/{len(sub)} cell types; "
                 f"FDR q < 0.25 in {n_fdr25}; FDR q < 0.05 in {n_fdr05}.")
        L.append("")

    L.append("SENSITIVITY ANALYSIS: THE SAME COMPARISON UNDER MAST")
    L.append("-" * 96)
    cmp_df = (prim[prim["phase"] == "post"][["cell_type", "nes", "fdr_q"]]
              .rename(columns={"nes": "ttest_post_nes", "fdr_q": "ttest_post_fdr"})
              .merge(sens[sens["phase"] == "post"][["cell_type", "nes", "fdr_q"]]
                     .rename(columns={"nes": "mast_post_nes",
                                      "fdr_q": "mast_post_fdr"}),
                     on="cell_type", how="inner"))
    cmp_df["same_direction"] = (
        np.sign(cmp_df["ttest_post_nes"]) == np.sign(cmp_df["mast_post_nes"]))
    cmp_df.to_csv(OUT / "nfkb_method_concordance.csv", index=False)
    L.append("  Both methods were run on the same cells, the same genes and the same")
    L.append("  contrast; only the test differs. MAST fits ~ condition + sample_id +")
    L.append("  cngeneson, and with four patients per arm the condition term is close")
    L.append("  to collinear with sample_id, so the two are not mutually confirmatory.")
    L.append("  The manuscript therefore reports the t-test throughout.")
    L.append(f"  {'cell type':<22}{'t-test NES':>12}{'MAST NES':>10}{'agree':>8}")
    for _, r in cmp_df.sort_values("ttest_post_nes", ascending=False).iterrows():
        L.append(f"  {r['cell_type']:<22}{r['ttest_post_nes']:>12.3f}"
                 f"{r['mast_post_nes']:>10.3f}"
                 f"{'yes' if r['same_direction'] else 'NO':>8}")
    agree = int(cmp_df["same_direction"].sum())
    rho = cmp_df["ttest_post_nes"].corr(cmp_df["mast_post_nes"], method="spearman")
    L.append(f"  Direction agrees in {agree}/{len(cmp_df)} cell types; "
             f"Spearman rho = {rho:.3f}.")
    L.append("")
    L.append("  NOTE FOR THE CODE RELEASE: in the prepared inputs,")
    L.append("  nfkb_rankings_13types_mast.csv is byte-identical to")
    L.append("  nfkb_rankings_13types_ttest_reproduce.csv, i.e. the file named '_mast'")
    L.append("  holds the t-test values that Fig. 5H plots. That is consistent with the")
    L.append("  Methods, but the filename is corrected before deposition.")
    L.append("")
    L.append("SPECIFICITY: WHAT OUTRANKS TNFa/NF-kB")
    L.append("-" * 96)
    post = prim[prim["phase"] == "post"].sort_values("rank")
    for _, r in post.iterrows():
        if r["rank"] == 1:
            L.append(f"  {r['cell_type']:<22} top-ranked Hallmark set")
        else:
            L.append(f"  {r['cell_type']:<22} rank {r['rank']}, outranked by: "
                     f"{r['sets_outranking_it']}")
    L.append("")
    L.append("  Revised wording: instead of 'every population exhibited elevated NF-kB")
    L.append("  pathway activity', the manuscript now reports the number of cell types")
    L.append("  with a positive NES and the FDR in each, and describes the finding as a")
    L.append("  coordinated inflammatory transcriptional programme in which TNFa/NF-kB")
    L.append("  is among the most consistently enriched components. Transcriptomic")
    L.append("  enrichment is not equated with biochemical pathway activation; no")
    L.append("  nuclear p65, phospho-p65 or IkB data exist for this cohort.")
    L.append("")


    rows = []
    for compartment, path in (("Epithelial", EPITHELIAL_H5AD),
                              ("Monocytes/Macrophages", MOMAC_H5AD)):
        for phase, col in (("Pre", "stomach_pre_grouping"),
                           ("Post", "stomach_post_grouping")):
            for gene in CYTOKINES:
                nr, r = sample_means(path, gene, phase, col)
                if nr is None or len(nr) < 2 or len(r) < 2:
                    continue
                u, p = stats.mannwhitneyu(nr, r, alternative="two-sided")
                rows.append(dict(
                    compartment=compartment, phase=phase, gene=gene,
                    n_NR=len(nr), n_R=len(r),
                    mean_NR=float(nr.mean()), mean_R=float(r.mean()),
                    rank_biserial_r=float(2.0 * u / (len(nr) * len(r)) - 1.0),
                    p_two_tailed=float(p)))
    cyto = pd.DataFrame(rows)
    cyto.to_csv(OUT / "epithelial_cytokines.csv", index=False)

    L.append("EPITHELIAL VERSUS MYELOID INFLAMMATORY CYTOKINE EXPRESSION")
    L.append("-" * 96)
    L.append(f"  {'compartment':<24}{'phase':<7}{'gene':<8}"
             f"{'mean NR':>10}{'mean R':>10}{'P':>10}")
    for _, r in cyto.iterrows():
        L.append(f"  {r['compartment']:<24}{r['phase']:<7}{r['gene']:<8}"
                 f"{r['mean_NR']:>10.4f}{r['mean_R']:>10.4f}{r['p_two_tailed']:>10.4f}")
    L.append("")
    epi_post = cyto[(cyto["compartment"] == "Epithelial") & (cyto["phase"] == "Post")]
    mm_post = cyto[(cyto["compartment"] == "Monocytes/Macrophages")
                   & (cyto["phase"] == "Post")]
    if len(epi_post) and len(mm_post):
        ratio = (epi_post.set_index("gene")["mean_NR"]
                 / mm_post.set_index("gene")["mean_NR"]).dropna()
        L.append("  Post-treatment non-responder epithelial expression as a fraction of")
        L.append("  monocyte/macrophage expression of the same gene:")
        for gene, v in ratio.items():
            L.append(f"     {gene:<8}{v * 100:6.1f}%")

    report = "\n".join(L)
    (OUT / "nfkb_specificity_report.txt").write_text(report, encoding="utf-8")
    print(report)

    _panel_nfkb(load_adopted())
    _panel_cytokines(cyto)


def _panel_nfkb(g):
    """Post-treatment NES per cell type under the primary test, with the FDR and"""
    d = (S9 / "S9_E"); d.mkdir(parents=True, exist_ok=True)
    post = (g[(g["method"] == PRIMARY) & (g["phase"] == "post")]
            .sort_values("nes"))
    fig, ax = plt.subplots(figsize=(7.5 * SCALE * CM, 5.0 * SCALE * CM))
    y = np.arange(len(post))
    colors = [COLOR_NR if q < 0.25 else "#cccccc" for q in post["fdr_q"]]
    ax.barh(y, post["nes"], color=colors, edgecolor="#444444", linewidth=0.5,
            height=0.65)
    for i, (_, r) in enumerate(post.iterrows()):
        ax.text(max(r["nes"], 0.0) + 0.05, i,
                f"q={r['fdr_q']:.2f}  #{r['rank']}/{r['n_sets']}",
                va="center", ha="left",
                fontsize=4.5 * SCALE, color="#333333")
    ax.axvline(0, color="#666666", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([LABELS[c] for c in post["cell_type"]],
                       fontsize=5.5 * SCALE)
    ax.set_xlabel("NES, TNF$\\alpha$ signalling via NF-$\\kappa$B\n"
                  "(post-treatment, non-responders vs responders)",
                  fontsize=6 * SCALE)
    ax.set_xlim(min(0, post["nes"].min()) - 0.3, post["nes"].max() + 1.9)
    ax.tick_params(axis="x", labelsize=5.5 * SCALE, width=0.8, length=3)
    ax.tick_params(axis="y", length=0)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="#444444",
                             linewidth=0.5, label=l)
               for c, l in ((COLOR_NR, "FDR q < 0.25"), ("#cccccc", "FDR q >= 0.25"))]
    ax.legend(handles=handles, loc="lower right", frameon=False,
              fontsize=5.5 * SCALE)
    fig.subplots_adjust(left=0.24, right=0.98, top=0.97, bottom=0.20)
    stem = d / "S9_E_nfkb_per_celltype"
    for ext in ("svg", "pdf", "png"):
        fig.savefig(f"{stem}.{ext}", dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"\nSaved {stem}.[svg|pdf|png]")


def _panel_cytokines(cyto):
    d = (S9 / "S9_F"); d.mkdir(parents=True, exist_ok=True)
    post = cyto[cyto["phase"] == "Post"]
    fig, ax = plt.subplots(figsize=(7.0 * SCALE * CM, 4.0 * SCALE * CM))
    genes = CYTOKINES
    x = np.arange(len(genes))
    w = 0.38
    for k, (comp, color) in enumerate((("Epithelial", "#4d4d4d"),
                                       ("Monocytes/Macrophages", "#B2182B"))):
        sub = post[post["compartment"] == comp].set_index("gene")
        vals = [sub["mean_NR"].get(gene, np.nan) for gene in genes]
        ax.bar(x + (k - 0.5) * w, vals, width=w, color=color, alpha=0.85,
               edgecolor="#333333", linewidth=0.5, label=comp)
    ax.set_xticks(x); ax.set_xticklabels(genes, fontsize=6 * SCALE, style="italic")
    ax.set_ylabel("Mean expression,\npost-treatment non-responders",
                  fontsize=6 * SCALE)
    ax.set_yscale("symlog", linthresh=0.01)
    ax.tick_params(axis="both", labelsize=5.5 * SCALE, width=0.8, length=3)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=5.5 * SCALE, loc="upper left")
    fig.subplots_adjust(left=0.19, right=0.98, top=0.95, bottom=0.16)
    stem = d / "S9_F_epithelial_vs_myeloid_cytokines"
    for ext in ("svg", "pdf", "png"):
        fig.savefig(f"{stem}.{ext}", dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.[svg|pdf|png]")


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--redraw-adopted-panel", action="store_true",
        help="redraw panel S9E from the adopted sound table and do nothing "
             "else. The full run recomputes the epithelial cytokine means from "
             "the h5ads and rewrites five outputs; this draws the one panel "
             "that reads the adopted table, and touches no analysis output.")
    if ap.parse_args().redraw_adopted_panel:
        _panel_nfkb(load_adopted())
    else:
        main()
