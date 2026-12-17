import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats

# 1. Load your D3 dataset (update filename and column names to match your CSV)
df = pd.read_csv("d3_chou_2025_lysosome_data.csv")

# Example expected columns: 'Group' (Young, Aged, Sporadic_AD, PSEN1),
# 'Lysosomal_pH', 'Repair_HalfLife_hr', 'Calcium_Level'
groups = ["Young", "Aged", "Sporadic_AD", "PSEN1"]
metrics = ["Lysosomal_pH", "Repair_HalfLife_hr", "Calcium_Level"]

# 2. Run summary stats + Kruskal-Wallis test across groups
for metric in metrics:
    print(f"\n--- Analysis for {metric} ---")
    summary = df.groupby("Group")[metric].agg(["count", "mean", "std", "median"])
    print(summary)

    group_data = [df[df["Group"] == g][metric].dropna() for g in groups]
    h_stat, p_val = stats.kruskal(*group_data)
    print(f"Kruskal-Wallis H = {h_stat:.3f}, p = {p_val:.4e}")

    # 3. Generate publication-ready boxplot with individual data points
    plt.figure(figsize=(7, 5))
    sns.boxplot(data=df, x="Group", y=metric, order=groups, palette="Set2", showfliers=False)
    sns.stripplot(data=df, x="Group", y=metric, order=groups, color="black", alpha=0.7, jitter=True)
    plt.title(f"{metric} Across Donor Groups (D3: Chou et al., 2025)\nKruskal-Wallis p = {p_val:.4e}")
    plt.ylabel(metric)
    plt.tight_layout()
    plt.savefig(f"D3_{metric}_boxplot.png", dpi=300)
    plt.close()