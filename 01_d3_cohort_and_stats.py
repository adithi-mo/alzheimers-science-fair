"""
01_d3_cohort_and_stats.py
Complete statistical analysis for Dataset D3 (Chou et al., 2025, Nature Cell Biology, PMC11991917).
Reproduces all demographic summaries, normality tests, ANOVA/Kruskal-Wallis, effect sizes (eta^2, Cohen's d),
correlations, repair kinetics clearance stats, and proteomics summaries reported in the Data Book.
"""

import os
from itertools import combinations
import numpy as np
import pandas as pd
from scipy import stats

DATA_DIR = "."  # Set to "data" if Excel files are inside a data/ folder
RESULTS_DIR = "results"
os.makedirs(RESULTS_DIR, exist_ok=True)

F_MOESM3 = os.path.join(DATA_DIR, "41556_2025_1623_MOESM3_ESM.xlsx")
F_MOESM15 = os.path.join(DATA_DIR, "41556_2025_1623_MOESM15_ESM.xlsx")
F_MOESM16 = os.path.join(DATA_DIR, "41556_2025_1623_MOESM16_ESM.xlsx")
GROUPS = ["Young", "Aged", "sAD", "fAD-PSEN1"]


def analyze_cohort_metadata():
    print("=" * 70)
    print("1. DONOR COHORT METADATA (MOESM3, Sheet S1)")
    print("=" * 70)
    s1_raw = pd.read_excel(F_MOESM3, sheet_name="S1", header=4)
    s1_t = s1_raw[s1_raw["Derivatives"].astype(str).str.contains("tNeuron", na=False)].copy()
    s1_t["Age_num"] = pd.to_numeric(s1_t["Age, years"], errors="coerce")

    def categorize(row):
        d = str(row["Diagnosis"]).strip()
        a = row["Age_num"]
        if d == "HC":
            return "Young_HC" if a < 45 else "Aged_HC"
        return d

    s1_t["Group"] = s1_t.apply(categorize, axis=1)
    print(f"Total tNeuron lines: {len(s1_t)}")
    print("\nSex breakdown:")
    print(s1_t.groupby(["Group", "Sex"]).size().unstack(fill_value=0))
    print("\nAge summary:")
    age_summary = s1_t.groupby("Group")["Age_num"].agg(["count", "mean", "std", "min", "max"])
    print(age_summary)
    age_summary.to_csv(os.path.join(RESULTS_DIR, "d3_cohort_summary.csv"))


def run_full_group_analysis(df, col, label):
    print("\n" + "=" * 70)
    print(f"2. GROUP ANALYSIS: {label}")
    print("=" * 70)
    summary = df.groupby("Group")[col].agg(["count", "mean", "std", "median", "min", "max"]).loc[GROUPS]
    print(summary.to_string())

    print("\nShapiro-Wilk Normality Tests:")
    for g in GROUPS:
        w, p = stats.shapiro(df[df["Group"] == g][col])
        print(f"  {g:10s}: W = {w:.4f}, p = {p:.4f}")

    g_vals = [df[df["Group"] == g][col].values for g in GROUPS]
    f_stat, f_p = stats.f_oneway(*g_vals)
    h_stat, h_p = stats.kruskal(*g_vals)

    grand_mean = df[col].mean()
    ss_between = sum(len(df[df["Group"] == g]) * (df[df["Group"] == g][col].mean() - grand_mean) ** 2 for g in GROUPS)
    ss_total = sum((df[col] - grand_mean) ** 2)
    eta_sq = ss_between / ss_total

    print(f"\nOne-way ANOVA:   F = {f_stat:.4f}, p = {f_p:.4e}, eta^2 = {eta_sq:.4f}")
    print(f"Kruskal-Wallis:  H = {h_stat:.4f}, p = {h_p:.4e}")

    print("\nPairwise Comparisons (Mann-Whitney U w/ Bonferroni + Welch t-test + Cohen's d):")
    rows = []
    for g1, g2 in combinations(GROUPS, 2):
        x1 = df[df["Group"] == g1][col].values
        x2 = df[df["Group"] == g2][col].values
        u, p_mw = stats.mannwhitneyu(x1, x2, alternative="two-sided")
        p_adj = min(p_mw * 6, 1.0)
        t_stat, p_w = stats.ttest_ind(x2, x1, equal_var=False)
        s_pooled = np.sqrt(((len(x1) - 1) * np.var(x1, ddof=1) + (len(x2) - 1) * np.var(x2, ddof=1)) / (len(x1) + len(x2) - 2))
        d = (np.mean(x2) - np.mean(x1)) / s_pooled
        pct = (np.mean(x2) / np.mean(x1) - 1) * 100
        print(f"  {g2:9s} vs {g1:9s}: diff={pct:+6.1f}%, d={d:+5.2f}, MW p_adj={p_adj:.4e}, Welch p={p_w:.4e}")
        rows.append({
            "Comparison": f"{g2} vs {g1}", "Pct_Change": pct, "Cohens_d": d,
            "MW_U": u, "MW_p_raw": p_mw, "MW_p_adj": p_adj, "Welch_t": t_stat, "Welch_p": p_w
        })
    pd.DataFrame(rows).to_csv(os.path.join(RESULTS_DIR, f"d3_pairwise_{col}.csv"), index=False)


def analyze_correlations():
    print("\n" + "=" * 70)
    print("3. CORRELATIONS WITH ABETA42 & MEMBRANE DAMAGE (Ext.7f, Ext.8a, Ext.8c, Ext.8d)")
    print("=" * 70)
    df7f = pd.read_excel(F_MOESM15, sheet_name="Ext.7f")
    ph_ab = df7f[["Unnamed: 0", "Y (Abeta42)", "X1 (Dextran-FITC)"]].dropna()
    ph_ab.columns = ["Group", "Abeta42", "Dextran_FITC"]
    ca_ab = df7f[["Unnamed: 4", "Y (Abeta42).1", "X1 (Cal-520)"]].dropna()
    ca_ab.columns = ["Group", "Abeta42", "Cal_520"]

    df8a = pd.read_excel(F_MOESM16, sheet_name="Ext.8a").dropna()
    df8a.columns = ["Group", "Abeta42", "CHMP2B"]
    df8c = pd.read_excel(F_MOESM16, sheet_name="Ext.8c").dropna()
    df8c.columns = ["Group", "Dextran_FITC", "CHMP2B", "Galectin_3"]
    df8d = pd.read_excel(F_MOESM16, sheet_name="Ext.8d").dropna()
    df8d.columns = ["Group", "Cal_520", "CHMP2B", "Galectin_3"]

    pairs = [
        ("Dextran-FITC vs Abeta42", ph_ab["Dextran_FITC"], ph_ab["Abeta42"]),
        ("Cal-520 vs Abeta42", ca_ab["Cal_520"], ca_ab["Abeta42"]),
        ("Dextran-FITC vs Galectin-3", df8c["Dextran_FITC"], df8c["Galectin_3"]),
        ("Dextran-FITC vs CHMP2B", df8c["Dextran_FITC"], df8c["CHMP2B"]),
        ("Cal-520 vs Galectin-3", df8d["Cal_520"], df8d["Galectin_3"]),
        ("Cal-520 vs CHMP2B", df8d["Cal_520"], df8d["CHMP2B"]),
        ("CHMP2B vs Abeta42", df8a["CHMP2B"], df8a["Abeta42"]),
    ]
    corr_rows = []
    for name, x, y in pairs:
        r, pr = stats.pearsonr(x, y)
        rho, prho = stats.spearmanr(x, y)
        print(f"  {name:28s} (n={len(x):2d}): Pearson r = {r:+.4f} (p={pr:.4e}) | Spearman rho = {rho:+.4f} (p={prho:.4e})")
        corr_rows.append({"Pair": name, "n": len(x), "Pearson_r": r, "Pearson_p": pr, "Spearman_rho": rho, "Spearman_p": prho})
    pd.DataFrame(corr_rows).to_csv(os.path.join(RESULTS_DIR, "d3_correlations.csv"), index=False)


def analyze_repair_kinetics():
    print("\n" + "=" * 70)
    print("4. LYSOSOMAL MEMBRANE REPAIR KINETICS (Ext.7b)")
    print("=" * 70)
    df7b = pd.read_excel(F_MOESM15, sheet_name="Ext.7b")
    timepoints = ["Ctrl", "30min", "Washout 1hr", "Washout 2hr", "Washout 8hr"]
    repair_rows = []
    for g_idx, g_name in enumerate(["Young", "Aged/sAD", "fAD-PSEN1"]):
        counts, means = [], []
        for t_idx, tp in enumerate(timepoints):
            col = df7b.columns[g_idx * 5 + t_idx]
            vals = pd.to_numeric(df7b[col].iloc[1:], errors="coerce").dropna()
            counts.append(len(vals))
            means.append(vals.mean())
            for v in vals:
                repair_rows.append({"Group": g_name, "Timepoint": tp, "Puncta": v})
        base = means[0]
        peak = means[1] - base
        rem_1 = (means[2] - base) / peak * 100
        rem_2 = (means[3] - base) / peak * 100
        rem_8 = (means[4] - base) / peak * 100
        print(f"  {g_name:10s}: n={counts} | Means={[round(m, 2) for m in means]} | % peak left: 1hr={rem_1:.1f}%, 2hr={rem_2:.1f}%, 8hr={rem_8:.1f}%")

    rep_df = pd.DataFrame(repair_rows)
    for tp in ["Washout 1hr", "Washout 2hr", "Washout 8hr"]:
        sub = rep_df[rep_df["Timepoint"] == tp]
        vals = [sub[sub["Group"] == g]["Puncta"].values for g in ["Young", "Aged/sAD", "fAD-PSEN1"]]
        h, p = stats.kruskal(*vals)
        _, p_ys = stats.mannwhitneyu(vals[0], vals[1])
        _, p_yf = stats.mannwhitneyu(vals[0], vals[2])
        print(f"  {tp:12s}: Kruskal-Wallis H={h:.2f}, p={p:.4e} | Young vs sAD p={p_ys:.4e} | Young vs PSEN1 p={p_yf:.4e}")


def analyze_proteomics():
    print("\n" + "=" * 70)
    print("5. PROTEOMICS SUMMARY (MOESM3, Sheet S4.(3), 6,015 Proteins)")
    print("=" * 70)
    prot = pd.read_excel(F_MOESM3, sheet_name="S4.(3) tNeuron protein quants")
    sad_fc = prot["Aged/sAD vs. Young FC (log2)"].dropna()
    psen_fc = prot["fAD-PSEN1 vs. Young FC (log2)"].dropna()
    print(f"Total proteins quantified: {len(prot)}")
    print(f"sAD vs Young (|log2FC| >= 0.5):       {(sad_fc.abs() >= 0.5).sum()} (up: {(sad_fc >= 0.5).sum()}, down: {(sad_fc <= -0.5).sum()})")
    print(f"fAD-PSEN1 vs Young (|log2FC| >= 0.5): {(psen_fc.abs() >= 0.5).sum()} (up: {(psen_fc >= 0.5).sum()}, down: {(psen_fc <= -0.5).sum()})")

    selected = [
        "ITPR1", "SIGMAR1", "VAPB", "BCAP31", "RMDN3", "MFN2", "FIS1",
        "ATP6V0D1", "ATP6V0C", "ATP6V0A1", "LGALS3", "CHMP2B", "CHMP4B", "PDCD6IP",
        "CAT", "SOD2", "GPX1", "GPX4", "PRDX3",
    ]
    sub = prot[prot["Gene Symbol"].isin(selected)].set_index("Gene Symbol").loc[selected]
    cols = ["Aged vs. Young\nFC (log2)", "Aged/sAD vs. Young FC (log2)", "Aged/sAD vs. Aged FC (log2)", "fAD-PSEN1 vs. Young FC (log2)"]
    print("\nTargeted Hypothesis Panel (log2 Fold Change):")
    print(sub[cols].round(3).to_string())
    sub[cols].to_csv(os.path.join(RESULTS_DIR, "d3_proteomics_panel.csv"))


def main():
    analyze_cohort_metadata()

    df7f = pd.read_excel(F_MOESM15, sheet_name="Ext.7f")
    ph_ab = df7f[["Unnamed: 0", "Y (Abeta42)", "X1 (Dextran-FITC)"]].dropna().copy()
    ph_ab.columns = ["Group", "Abeta42", "Dextran_FITC"]
    run_full_group_analysis(ph_ab, "Dextran_FITC", "Lysosomal pH (Dextran-FITC)")

    df7e = pd.read_excel(F_MOESM15, sheet_name="Ext.7e")
    ca_rows = []
    for col in df7e.columns:
        grp = col.rsplit("_", 1)[0]
        grp = "sAD" if grp == "Aged/sAD" else grp
        for val in df7e[col].dropna():
            ca_rows.append({"Group": grp, "Cal_520": float(val)})
    ca_full = pd.DataFrame(ca_rows)
    run_full_group_analysis(ca_full, "Cal_520", "Lysosomal Calcium (Cal-520)")

    analyze_correlations()
    analyze_repair_kinetics()
    analyze_proteomics()
    print("\nAll summary CSVs saved to:", RESULTS_DIR)


if __name__ == "__main__":
    main()
