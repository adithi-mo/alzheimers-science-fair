"""
03_generate_figure3_repair_kinetics.py
Generates Figure 3 (lysosomal membrane repair kinetics after LLOME washout) for Dataset D3.
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

DATA_DIR = "."
OUT_FILE = "Figure_3_Repair_Kinetics.png"

sns.set_theme(style="whitegrid", context="notebook", font_scale=1.05)


def main():
    f_moesm15 = os.path.join(DATA_DIR, "41556_2025_1623_MOESM15_ESM.xlsx")
    df7b = pd.read_excel(f_moesm15, sheet_name="Ext.7b")
    timepoints = ["Ctrl", "30min", "Washout 1hr", "Washout 2hr", "Washout 8hr"]

    repair_rows = []
    for g_idx, g_name in enumerate(["Young", "Aged/sAD", "fAD-PSEN1"]):
        for t_idx, tp in enumerate(timepoints):
            col = df7b.columns[g_idx * 5 + t_idx]
            vals = pd.to_numeric(df7b[col].iloc[1:], errors="coerce").dropna()
            for v in vals:
                repair_rows.append({"Group": g_name, "Timepoint": tp, "Puncta": v})
    rep_df = pd.DataFrame(repair_rows)

    fig, ax = plt.subplots(figsize=(9.5, 5.5))
    rep_palette = {"Young": "#4C72B0", "Aged/sAD": "#C44E52", "fAD-PSEN1": "#8172B3"}
    sns.pointplot(
        data=rep_df, x="Timepoint", y="Puncta", hue="Group", order=timepoints,
        palette=rep_palette, errorbar="se", markers=["o", "s", "^"], capsize=0.1, ax=ax
    )
    ax.set_title("Dataset D3 (Ext.7b): Impaired Lysosomal Membrane Repair Kinetics After LLOME Washout",
                 fontsize=12.5, fontweight="bold")
    ax.set_ylabel("Lysosomal Damage Puncta per Neuron (Mean ± SEM)")
    ax.set_xlabel("Condition / Recovery Timepoint")
    ax.legend(title="Donor Group", frameon=True, loc="upper right")
    ax.annotate(
        "sAD & PSEN1 remain\nseverely elevated\n(p < 1e-9 vs Young)",
        xy=(3, 23.2), xytext=(2.15, 11.0),
        arrowprops=dict(arrowstyle="->", color="black", lw=1.2),
        fontsize=9.5, bbox=dict(boxstyle="round,pad=0.35", fc="#FFF8DC", ec="gray")
    )
    plt.tight_layout()
    plt.savefig(OUT_FILE, dpi=300)
    plt.close()
    print(f"Saved {OUT_FILE}")


if __name__ == "__main__":
    main()
