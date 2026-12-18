"""
04_generate_figure4_proteomics_heatmap.py
Generates Figure 4 (targeted MAM, V-ATPase, lysosomal repair, and oxidative stress proteomics heatmap) for Dataset D3.
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

DATA_DIR = "."
OUT_FILE = "Figure_4_Proteomics_Heatmap.png"

sns.set_theme(style="whitegrid", context="notebook", font_scale=1.05)


def main():
    f_moesm3 = os.path.join(DATA_DIR, "41556_2025_1623_MOESM3_ESM.xlsx")
    prot = pd.read_excel(f_moesm3, sheet_name="S4.(3) tNeuron protein quants")

    selected_genes = [
        "ITPR1", "SIGMAR1", "VAPB", "BCAP31", "RMDN3", "MFN2", "FIS1",
        "ATP6V0D1", "ATP6V0C", "ATP6V0A1", "LGALS3", "CHMP2B", "CHMP4B", "PDCD6IP",
        "CAT", "SOD2", "GPX1", "GPX4", "PRDX3",
    ]
    p_sub = prot[prot["Gene Symbol"].isin(selected_genes)].set_index("Gene Symbol").loc[selected_genes]
    heat_df = p_sub[
        ["Aged vs. Young\nFC (log2)", "Aged/sAD vs. Young FC (log2)", "fAD-PSEN1 vs. Young FC (log2)"]
    ].copy()
    heat_df.columns = ["Aged vs. Young", "sAD vs. Young", "fAD-PSEN1 vs. Young"]

    fig, ax = plt.subplots(figsize=(9.5, 8.5))
    sns.heatmap(
        heat_df, cmap="RdBu_r", center=0, vmin=-0.6, vmax=0.6, annot=True, fmt=".2f",
        linewidths=0.6, cbar_kws={"label": "log2 Fold Change vs. Young", "pad": 0.22}, ax=ax
    )
    ax.set_title("Dataset D3 Proteomics (6,015 Proteins): MAM, Lysosome & Oxidative Stress Markers",
                 fontsize=12, fontweight="bold", pad=12)
    ax.set_ylabel("Protein (Gene Symbol)")
    ax.axhline(7, color="black", lw=2)
    ax.axhline(14, color="black", lw=2)
    ax.text(3.08, 3.5, "MAM / ER-Mito\nTethers & Ca²⁺", va="center", ha="left", fontsize=9.5, fontweight="bold")
    ax.text(3.08, 10.5, "V-ATPase &\nLysosome Repair", va="center", ha="left", fontsize=9.5, fontweight="bold")
    ax.text(3.08, 16.5, "Oxidative\nStress", va="center", ha="left", fontsize=9.5, fontweight="bold")
    plt.tight_layout()
    plt.savefig(OUT_FILE, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved {OUT_FILE}")


if __name__ == "__main__":
    main()
