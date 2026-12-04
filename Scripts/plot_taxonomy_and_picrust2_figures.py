#!/usr/bin/env python3
"""
Generate Publication-Ready Taxonomy (Top 10 Phyla & Top 10 Genera) and
PICRUSt2 Functional Prediction Figures (300 DPI, no headings, no in-bar labels).
"""

import os
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = "/home/kallyan/Downloads/robel/robel_new_sample"
TAX_DIR = os.path.join(BASE_DIR, "01_ASV_and_Taxonomy_Results")
PIC_DIR = os.path.join(BASE_DIR, "02_PICRUSt2_Functional_Results")
SAMPLES = ["A1", "A2", "A3", "A4"]

PALETTE_11 = [
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#aec7e8",
    "#bdbdbd",
]
SAMPLE_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]


def make_tax_plots(csv_fp, name_col, level_label, out_combined, out_stacked, italicize_names=False):
    df = pd.read_csv(csv_fp)
    for s in SAMPLES:
        df[f"{s}_Pct_Exact"] = df[f"{s}_Reads"] / df[f"{s}_Reads"].sum() * 100.0
    exact_cols = [f"{s}_Pct_Exact" for s in SAMPLES]

    top10 = df.head(10).copy()
    others_vals = 100.0 - top10[exact_cols].sum(axis=0)
    others_row = pd.DataFrame({name_col: ["Others (<Top 10)"], **{c: [max(0.0, others_vals[c])] for c in exact_cols}})
    plot_df = pd.concat([top10[[name_col] + exact_cols], others_row], ignore_index=True)

    def fmt_label(txt, is_other=False):
        if is_other or not italicize_names:
            return txt
        if txt.startswith("Unclassified "):
            rest = txt.replace("Unclassified ", "")
            return f"Unclassified $\\it{{{rest}}}$"
        return f"$\\it{{{txt}}}$"

    x = np.arange(len(SAMPLES))

    # 1. Combined Two-Panel Figure (Stacked + Grouped Horizontal Bar Plot)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.0), dpi=300, gridspec_kw={"width_ratios": [1.0, 1.3]})
    bottom = np.zeros(len(SAMPLES))
    for i, row in plot_df.iterrows():
        vals = row[exact_cols].values.astype(float)
        lbl = fmt_label(row[name_col], is_other=(i == 10))
        ax1.bar(x, vals, bottom=bottom, width=0.58, color=PALETTE_11[i], edgecolor="white", linewidth=0.6, label=lbl)
        bottom += vals

    ax1.set_xticks(x)
    ax1.set_xticklabels(SAMPLES, fontsize=11, fontweight="bold")
    ax1.set_ylabel("Relative Abundance (%)", fontsize=11, fontweight="bold")
    ax1.set_xlabel("Sample", fontsize=11, fontweight="bold")
    ax1.set_ylim(0, 100)
    ax1.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=True, fontsize=9, title=level_label, title_fontsize=9.5)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    top10_rev = top10.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(top10_rev))
    h = 0.2
    max_val = top10_rev[exact_cols].values.max()
    for s_idx, s in enumerate(SAMPLES):
        vals = top10_rev[f"{s}_Pct_Exact"].values.astype(float)
        offset = (s_idx - 1.5) * h
        ax2.barh(y + offset, vals, height=h, color=SAMPLE_COLORS[s_idx], edgecolor="none", alpha=0.92, label=s)

    ax2.set_yticks(y)
    ax2.set_yticklabels([fmt_label(t, False) for t in top10_rev[name_col]], fontsize=9.5)
    ax2.set_xlabel("Relative Abundance (%)", fontsize=11, fontweight="bold")
    ax2.set_xlim(0, max_val * 1.08)
    ax2.legend(loc="lower right", title="Sample", frameon=True, fontsize=9.5)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)

    plt.tight_layout()
    plt.savefig(os.path.join(TAX_DIR, f"{out_combined}.png"), dpi=300, bbox_inches="tight")
    plt.close()

    # 2. Standalone Stacked Bar Plot
    fig, ax = plt.subplots(figsize=(7.0, 5.8), dpi=300)
    bottom = np.zeros(len(SAMPLES))
    for i, row in plot_df.iterrows():
        vals = row[exact_cols].values.astype(float)
        lbl = fmt_label(row[name_col], is_other=(i == 10))
        ax.bar(x, vals, bottom=bottom, width=0.55, color=PALETTE_11[i], edgecolor="white", linewidth=0.6, label=lbl)
        bottom += vals

    ax.set_xticks(x)
    ax.set_xticklabels(SAMPLES, fontsize=11, fontweight="bold")
    ax.set_ylabel("Relative Abundance (%)", fontsize=11, fontweight="bold")
    ax.set_xlabel("Sample", fontsize=11, fontweight="bold")
    ax.set_ylim(0, 100)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=True, fontsize=9.5, title=level_label, title_fontsize=10)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    plt.tight_layout()
    plt.savefig(os.path.join(TAX_DIR, f"{out_stacked}.png"), dpi=300, bbox_inches="tight")
    plt.close()


def make_picrust2_plots():
    pwy_sorted = pd.read_csv(os.path.join(PIC_DIR, "picrust2_top25_pathways_summary.csv"))

    # 1. Top 25 MetaCyc Pathways Row Z-Score Heatmap
    top25 = pwy_sorted.head(25).copy()
    labels = [f"{r['pathway']}: {str(r['description'])[:48]}" for _, r in top25.iterrows()]
    mat = top25[[f"{s}_RelAbund_Pct" for s in SAMPLES]].values
    row_mean = mat.mean(axis=1, keepdims=True)
    row_std = mat.std(axis=1, keepdims=True)
    row_std[row_std == 0] = 1
    z_mat = (mat - row_mean) / row_std

    fig, ax = plt.subplots(figsize=(8.5, 9.2), dpi=300)
    im = ax.imshow(z_mat, cmap="RdBu_r", aspect="auto", vmin=-1.8, vmax=1.8)
    ax.set_xticks(range(len(SAMPLES)))
    ax.set_xticklabels(SAMPLES, fontsize=11, fontweight="bold")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=9)
    cbar = plt.colorbar(im, ax=ax, shrink=0.6, pad=0.03)
    cbar.set_label("Row Z-Score (Relative Abundance)", fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(PIC_DIR, "Figure_PICRUSt2_Pathway_Heatmap.png"), dpi=300, bbox_inches="tight")
    plt.close()

    # 2. Top 15 MetaCyc Pathways Grouped Horizontal Bar Plot
    top15 = pwy_sorted.head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(9.2, 6.5), dpi=300)
    y = np.arange(len(top15))
    height = 0.2
    for idx, s in enumerate(SAMPLES):
        ax.barh(y + (idx - 1.5) * height, top15[f"{s}_RelAbund_Pct"], height, label=s, color=SAMPLE_COLORS[idx], alpha=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['pathway']}: {str(r['description'])[:45]}" for _, r in top15.iterrows()], fontsize=9)
    ax.set_xlabel("Relative Abundance (%) of Total Predicted Pathway Counts", fontsize=10, fontweight="bold")
    ax.legend(title="Sample", loc="lower right")
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    plt.tight_layout()
    plt.savefig(os.path.join(PIC_DIR, "Figure_PICRUSt2_Top_Pathways_Barplot.png"), dpi=300, bbox_inches="tight")
    plt.close()


if __name__ == "__main__":
    make_tax_plots(
        os.path.join(TAX_DIR, "phylum_abundance_summary.csv"),
        "Phylum",
        "Phyla",
        "Figure_Top10_Phylum_Abundance_Barplot",
        "Figure_Top10_Phylum_Stacked_Only",
        italicize_names=False,
    )
    make_tax_plots(
        os.path.join(TAX_DIR, "genus_abundance_summary.csv"),
        "Genus_or_Taxon",
        "Genera",
        "Figure_Top10_Genus_Abundance_Barplot",
        "Figure_Top10_Genus_Stacked_Only",
        italicize_names=True,
    )
    make_picrust2_plots()
    print("Successfully generated all taxonomy and PICRUSt2 figures.")
