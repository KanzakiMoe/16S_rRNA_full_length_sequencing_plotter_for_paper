import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# data input
file_path = "species.csv"   
level = "p"                 
top_n = 6

df = pd.read_csv(file_path, sep=None, engine="python")

taxonomy_col = df.columns[0]
sample_cols = df.columns[1:]

ranks = ["d__", "p__", "c__", "o__", "f__", "g__", "s__"]

tax = df[taxonomy_col].astype(str)

# extract taxonomic levels
for i, r in enumerate(ranks):
    if i < len(ranks) - 1:
        r_next = ranks[i + 1]
        df[r[:-2]] = tax.str.extract(
            rf"{r}([^;| ]+)(?=.*{r_next})",
            expand=False
        )
    else:
        df[r[:-2]] = tax.str.extract(
            rf"{r}([^;| ]+)",
            expand=False
        )

df.fillna("Unclassified", inplace=True)
results = {}

# summarize at specified taxonomic level
for sample in sample_cols:
    summary = (
        df.groupby(level)[sample]
        .sum()
        .pipe(lambda x: x / x.sum() * 100)
        .round(2)
        .reset_index()
        .rename(columns={sample: "Percentage"})
        .sort_values("Percentage", ascending=False)
    )

    results[sample] = summary
    
    summary.to_excel(f"{sample}_{level}_percentage_sorted.xlsx", index=False)

# Pie chart colors preset
all_phyla = set()

for summary in results.values():
    all_phyla.update(summary["p"].tolist())

all_phyla.add("Others")

all_phyla = sorted(all_phyla)

colors = plt.get_cmap("gist_rainbow")(np.linspace(0, 1, 15))


phylum_color_map = {
    phylum: colors[i % len(colors)]
    for i, phylum in enumerate(all_phyla)
}

# Pie charts
for sample, summary in results.items():
    top = summary.iloc[:top_n]
    others = summary.iloc[top_n:]["Percentage"].sum()

    plot_data = top.copy()
    if others > 0:
        plot_data.loc[len(plot_data)] = ["Others", round(others, 2)]

    plot_colors = [
        phylum_color_map[p] for p in plot_data["p"]
    ]

    plt.figure(figsize=(6, 6))
    plt.pie(
        plot_data["Percentage"],
        labels=plot_data["p"],
        colors=plot_colors,
        autopct="%1.1f%%",
        startangle=90
    )

    plt.title(f"{sample[-1:]} (Phylum level)")
    plt.tight_layout()
    plt.savefig(f"{sample}_p_pie.png", dpi=300)
    plt.show()

# Bar chart parameters for genus level
genus_level = "g"
top_n_genus = 10
genus_results = {}

# exclude unclassified genus
def is_unclassified_genus(x):
    if pd.isna(x):
        return True
    x = str(x)
    return (
        x in ["Unclassified", "__", ""] or
        "uncultured" in x.lower() or
        "metagenome" in x.lower()
    )

def filter_unclassified_genus(df, genus_col="g"):
    return df[
        (df[genus_col] != "Unclassified") &
        (df[genus_col] != "__") &
        (df[genus_col] != "") &
        (~df[genus_col].str.contains("uncultured", case=False, na=False)) &
        (~df[genus_col].str.contains("metagenome", case=False, na=False))
    ]

genus_results = {}

for sample in sample_cols:
    # summarize at genus level
    summary = (
        df.groupby("g")[sample]
        .sum()
        .reset_index()
    )

    # exclude unclassified genus into "Others"
    summary["Group"] = summary["g"].apply(
        lambda x: "Others" if is_unclassified_genus(x) else x
    )

    # calculate percentage
    summary = (
        summary.groupby("Group")[sample]
        .sum()
        .pipe(lambda x: x / x.sum() * 100)
        .round(2)
        .reset_index()
        .rename(columns={
            "Group": "g",
            sample: "Percentage"
        })
        .sort_values("Percentage", ascending=False)
    )

    genus_results[sample] = summary

    summary.to_excel(f"{sample}_g_percentage_with_others.xlsx", index=False)

# Bar charts
for sample, summary in genus_results.items():
    top = summary[summary["g"] != "Others"].iloc[:top_n_genus]
    others = summary[summary["g"] == "Others"]["Percentage"].sum()

    plot_data = top.copy()
    plot_data.loc[len(plot_data)] = ["Others", round(others, 2)]

    plt.figure(figsize=(8, 4))

    bars = plt.bar(
        plot_data["g"],
        plot_data["Percentage"]
    )

    # add perncentage labels on top of bars
    for bar in bars:
        height = bar.get_height()
        plt.text(
            bar.get_x() + bar.get_width() / 2,
            height,
            f"{height:.2f}%",
            ha="center",
            va="bottom",
            fontsize=9
        )

    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Relative abundance (%)")
    plt.title(f"{sample[-1:]} (Genus level)")
    plt.tight_layout()

    plt.savefig(f"{sample}_g_bar.png", dpi=300)
    plt.show()
