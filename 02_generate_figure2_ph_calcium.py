"""
02_generate_figure2_ph_calcium.py
Generates Figure 2 (4-panel lysosomal pH, calcium, and Abeta42 correlation plot) for Dataset D3.
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

DATA_DIR = "."
OUT_FILE = "Figure_2_Lysosomal_pH_Calcium.png"

sns.set_theme(style="whitegrid", context="notebook", font_scale=1.05)
PALETTE = {"Young": "#4C72B0", "Aged": "#DD8452", "sAD": "#C44E52", "fAD-PSEN1": "#8172B3"}
GROUPS = ["Young", "Aged", "sAD", "fAD-PSEN1"]


def main():
    f_moesm15 = os.path.join(DATA_DIR, "41556_2025_1623_MOESM15_ESM.xlsx")
    df7f = pd.read_excel(f_moesm15, sheet_name="Ext.7f")

    ph_ab = df7f[["Unnamed: 0", "Y (Abeta42)", "X1 (Dextran-FITC)"]].dropna().copy()
    ph_ab.columns = ["Group", "Abeta42", "Dextran_FITC"]

    ca_ab = df7f[["Unnamed: 4", "Y (Abeta42).1", "X1 (Cal-520)"]].dropna().copy()
    ca_ab.columns = ["Group", "Abeta42", "Cal_520"]

    df7e = pd.read_excel(f_moesm15, sheet_name="Ext.7e")
    ca_rows = []
    for col in df7e.columns:
        grp = col.rsplit("_", 1)[0]
        grp = "sAD" if grp == "Aged/sAD" else grp
        for val in df7e[col].dropna():
            ca_rows.append({"Group": grp, "Cal_520": float(val)})
    ca_full = pd.DataFrame(ca_rows)

    fig, axes = plt.subplots(2, 2, figsize=(13, 10))
    fig.suptitle(
        "Dataset D3 (Chou et al., 2025): Lysosomal Deacidification, Calcium Depletion & Aβ42 Accumulation",
        fontsize=14, fontweight="bold", y=0.98
    )

    # Panel A: Lysosomal pH (Dextran-FITC)
    ax = axes[0, 0]
    sns.boxplot(data=ph_ab, x="Group", y="Dextran_FITC", order=GROUPS, palette=PALETTE, showfliers=False, width=0.55, ax=ax)
    sns.stripplot(data=ph_ab, x="Group", y="Dextran_FITC", order=GROUPS, color="black", alpha=0.75, size=5.5, jitter=0.15, ax=ax)
    ax.set_title("A. Lysosomal pH (Dextran-FITC; Higher = More Alkaline)\nANOVA p = 8.23e-5 | Kruskal-Wallis p = 0.0013", fontsize=11)
    ax.set_ylabel("Normalized Dextran-FITC Intensity")
    ax.set_xlabel("")
    ax.plot([0, 0, 2, 2], [1.62, 1.66, 1.66, 1.62], lw=1.2, c="black")
    ax.text(1, 1.67, "** (adj p = 0.0048)", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax.set_ylim(0.75, 1.78)

    # Panel B: Lysosomal Calcium (Cal-520)
    ax = axes[0, 1]
    sns.boxplot(data=ca_full, x="Group", y="Cal_520", order=GROUPS, palette=PALETTE, showfliers=False, width=0.55, ax=ax)
    sns.stripplot(data=ca_full, x="Group", y="Cal_520", order=GROUPS, color="black", alpha=0.75, size=5.5, jitter=0.15, ax=ax)
    ax.set_title("B. Lysosomal Calcium (Cal-520)\nANOVA p = 1.47e-12 | Kruskal-Wallis p = 1.93e-5", fontsize=11)
    ax.set_ylabel("Normalized Cal-520 Intensity")
    ax.set_xlabel("")
    ax.plot([0, 0, 2, 2], [1.18, 1.21, 1.21, 1.18], lw=1.2, c="black")
    ax.text(1, 1.22, "** (adj p = 0.0025)", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax.plot([1, 1, 2, 2], [0.83, 0.86, 0.86, 0.83], lw=1.2, c="black")
    ax.text(1.5, 0.87, "* (adj p = 0.037)", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_ylim(0.45, 1.32)

    # Panel C: Dextran-FITC vs Abeta42
    ax = axes[1, 0]
    r_ph, p_ph = stats.pearsonr(ph_ab["Dextran_FITC"], ph_ab["Abeta42"])
    sns.regplot(data=ph_ab, x="Dextran_FITC", y="Abeta42", scatter=False, color="#333333", line_kws={"ls": "--", "lw": 1.8}, ax=ax)
    sns.scatterplot(data=ph_ab, x="Dextran_FITC", y="Abeta42", hue="Group", hue_order=GROUPS, palette=PALETTE, s=70, edgecolor="black", ax=ax)
    ax.set_title(f"C. Lysosomal Deacidification vs. Intracellular Aβ42\nPearson r = {r_ph:.3f}, p = {p_ph:.2e} (n = {len(ph_ab)})", fontsize=11)
    ax.set_xlabel("Dextran-FITC Intensity (Higher = Higher Lysosomal pH)")
    ax.set_ylabel("Intracellular Aβ42 Level")
    ax.legend(title="Group", frameon=True, loc="upper left", fontsize=9)

    # Panel D: Cal-520 vs Abeta42
    ax = axes[1, 1]
    r_ca, p_ca = stats.pearsonr(ca_ab["Cal_520"], ca_ab["Abeta42"])
    sns.regplot(data=ca_ab, x="Cal_520", y="Abeta42", scatter=False, color="#333333", line_kws={"ls": "--", "lw": 1.8}, ax=ax)
    sns.scatterplot(data=ca_ab, x="Cal_520", y="Abeta42", hue="Group", hue_order=GROUPS, palette=PALETTE, s=70, edgecolor="black", ax=ax)
    ax.set_title(f"D. Lysosomal Calcium Depletion vs. Intracellular Aβ42\nPearson r = {r_ca:.3f}, p = {p_ca:.2e} (n = {len(ca_ab)})", fontsize=11)
    ax.set_xlabel("Cal-520 Intensity (Lysosomal Ca²⁺)")
    ax.set_ylabel("Intracellular Aβ42 Level")
    ax.legend(title="Group", frameon=True, loc="upper right", fontsize=9)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(OUT_FILE, dpi=300)
    plt.close()
    print(f"Saved {OUT_FILE}")


if __name__ == "__main__":
    main()
