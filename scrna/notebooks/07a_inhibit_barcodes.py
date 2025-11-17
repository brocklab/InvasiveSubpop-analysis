# 07a barcode inhibition
# %%
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import plotly.graph_objects as go
import scanpy as sc
import numpy as np
from scipy.stats import fisher_exact
# %%
#Load in adata 
file_path="../data/anndataObjects/"
adata=sc.read_h5ad(file_path+"05b_hcc1806_pheno.h5ad")

# %%
inhib_paths={
    "Rac1_inhib":"../../targeted/SubpopInhibit/Rac_top_sequences.csv",
    "RhoA_inhib":"../../targeted/SubpopInhibit/Rhoa_top_sequences.csv",
    "Krt13_inhib":"../../targeted/SubpopInhibit/Krt_top_sequences.csv",
    "Cldn7_inhib":"../../targeted/SubpopInhibit/Cldn_top_sequences.csv"}

# %%
mega1_inv_key="3,10"
mega1_pt_key="0,1,2"
mega2_inv_key="9,12"
mega2_pt_key="4,5,7"
noninv_key="8"

def assign_groups(sc_label):
    if sc_label == mega1_inv_key:
        return "Inv-1"
    elif sc_label == mega1_pt_key:
        return "PT-1"
    elif sc_label == mega2_inv_key:
        return "Inv-2"
    elif sc_label == mega2_pt_key:
        return "PT-2"
    elif sc_label == noninv_key:
        return "Non-Inv"
    else:
        return "other"

adata.obs['invasive_group']=adata.obs['superClusters'].astype(str).apply(assign_groups).astype("category")
# %%

group_labels = ["Inv-1", "PT-1", "Inv-2", "PT-2", "Non-Inv"]
summary_rows = []

for cond, path in inhib_paths.items():
    # Load inhibited barcodes (expects header "sequence")
    barcodes = pd.read_csv(path)["sequence"].astype(str).str.strip().tolist()
    match_col = f"{cond}_match"
    adata.obs[match_col] = adata.obs["collapsedLineages"].isin(barcodes).astype(int)

    # UMAP overlay
    sc.pl.umap(
        adata,
        color=match_col,
        title=f"UMAP: {cond} matching cells",
        palette=["lightgray", "red"],
        size=40
    )

    # Count breakdown among matches
    matched = adata.obs[adata.obs[match_col] == 1]
    counts = matched["invasive_group"].value_counts().reindex(group_labels, fill_value=0)
    total_matches = counts.sum()
    percents = (counts / total_matches * 100).round(2) if total_matches > 0 else pd.Series({g: 0 for g in group_labels})

    # Enrichment tests: for each fine group vs rest
    enrichment = {}
    for grp in group_labels:
        a = ((adata.obs["invasive_group"] == grp) & (adata.obs[match_col] == 1)).sum()  # in group & matched
        b = ((adata.obs["invasive_group"] == grp) & (adata.obs[match_col] == 0)).sum()  # in group & not matched
        c = ((adata.obs["invasive_group"] != grp) & (adata.obs[match_col] == 1)).sum()  # not group & matched
        d = ((adata.obs["invasive_group"] != grp) & (adata.obs[match_col] == 0)).sum()  # not group & not matched
        oddsratio, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        enrichment[f"{grp}_oddsratio"] = oddsratio
        enrichment[f"{grp}_pval"] = pval

    summary_rows.append({
        "Condition": cond,
        **{f"{grp}_count": counts[grp] for grp in group_labels},
        **{f"{grp}_percent": percents[grp] for grp in group_labels},
        "Total_matches": total_matches,
        **{f"{grp}_oddsratio": enrichment[f"{grp}_oddsratio"] for grp in group_labels},
        **{f"{grp}_pval": enrichment[f"{grp}_pval"] for grp in group_labels},
    })

# Compile summary table
summary_df = pd.DataFrame(summary_rows)

# Format p-values for readability
for grp in group_labels:
    summary_df[f"{grp}_pval"] = summary_df[f"{grp}_pval"].apply(lambda x: f"{x:.2e}")
# %%
# stacked bar plots
percent_cols = [f"{grp}_percent" for grp in group_labels]
plot_df = summary_df.set_index("Condition")[percent_cols]

fig, ax = plt.subplots(figsize=(8, 5))
bottom = np.zeros(len(plot_df))
x = np.arange(len(plot_df))
for grp in group_labels:
    col = f"{grp}_percent"
    vals = plot_df[col].values
    ax.bar(x, vals, bottom=bottom, label=grp)
    bottom += vals
ax.set_xticks(x)
ax.set_xticklabels(plot_df.index, rotation=45, ha="right")
ax.set_ylabel("Percent of matched barcodes")
ax.set_title("Composition of matched barcodes per inhibition condition")
ax.legend(title="Group", bbox_to_anchor=(1.05, 1), loc="upper left")
plt.tight_layout()
plt.show()
# %%
# heatmap of log2 odds ratios
# Build matrices
or_matrix = pd.DataFrame(
    {row["Condition"]: [float(row[f"{grp}_oddsratio"]) for grp in group_labels]
     for _, row in summary_df.iterrows()},
    index=group_labels
)
# Safe log2; replace zeros (shouldn't happen often) with np.nan to avoid -inf
log2_or = np.log2(or_matrix.replace(0, np.nan))

# p-value matrix (parse string to float)
def parse_pval(x):
    try:
        return float(x)
    except:
        return np.nan

pval_matrix = pd.DataFrame(
    {row["Condition"]: [parse_pval(row[f"{grp}_pval"]) for grp in group_labels]
     for _, row in summary_df.iterrows()},
    index=group_labels
)

# Build annotation matrix with combined label + log2OR
annot = []
for grp in group_labels:
    row = []
    for cond in summary_df["Condition"]:
        or_val = or_matrix.loc[grp, cond]
        log2val = log2_or.loc[grp, cond]
        pval = pval_matrix.loc[grp, cond]
        if pd.isna(pval):
            sig = "ns"
        elif pval < 0.05:
            if or_val > 1:
                sig = "Enriched"
            elif or_val < 1:
                sig = "Depleted"
            else:
                sig = "ns"
        else:
            sig = "ns"
        # Format log2 OR to one decimal
        log2_fmt = f"{log2val:.1f}" if not pd.isna(log2val) else "NA"
        cell_label = f"{sig}\n{log2_fmt}"
        row.append(cell_label)
    annot.append(row)
annot = np.array(annot)

# Plot heatmap
fig, ax = plt.subplots(figsize=(8, 5))
# Center colormap at 0
vmax = np.nanmax(np.abs(log2_or.values))
im = ax.imshow(log2_or, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax)

# Axis ticks/labels
ax.set_xticks(np.arange(len(log2_or.columns)))
ax.set_yticks(np.arange(len(log2_or.index)))
ax.set_xticklabels(log2_or.columns, rotation=45, ha="right")
ax.set_yticklabels(log2_or.index)
ax.set_title("log2 Odds Ratio with Enrichment/Depletion annotation")

# Overlay the combined label
for i in range(log2_or.shape[0]):
    for j in range(log2_or.shape[1]):
        text = annot[i, j]
        ax.text(j, i, text, ha="center", va="center", color="black", fontsize=9)

# Colorbar
cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cbar.set_label("log2 Odds Ratio")

plt.tight_layout()
plt.show()
# %%
# odds ratio barplots
for grp in group_labels:
    fig, ax = plt.subplots(figsize=(6, 4))
    ors = summary_df[f"{grp}_oddsratio"].astype(float)
    conditions = summary_df["Condition"]
    ax.bar(conditions, ors)
    ax.set_yscale("log")
    ax.set_title(f"Odds Ratios for {grp} enrichment across inhibition conditions")
    ax.set_ylabel("Odds Ratio (log scale)")
    ax.set_xticklabels(conditions, rotation=45, ha="right")
    ax.axhline(1, linestyle="--")
    plt.tight_layout()
    plt.show()
# %%
