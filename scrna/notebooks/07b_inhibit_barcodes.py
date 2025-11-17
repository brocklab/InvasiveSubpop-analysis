# %%
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import plotly.graph_objects as go
import scanpy as sc
import numpy as np
from scipy.stats import fisher_exact
import scipy.sparse as sp
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
# %%
#Load in adata 
file_path="../data/anndataObjects/"
adata=sc.read_h5ad(file_path+"05b_hcc1806_pheno.h5ad")

# %%
inhib_paths={
    "Rac1":"../../targeted/SubpopInhibit/Rac_top_sequences.csv",
    "RhoA":"../../targeted/SubpopInhibit/Rhoa_top_sequences.csv",
    "siKRT13":"../../targeted/SubpopInhibit/Krt_top_sequences.csv",
    "siCLDN7":"../../targeted/SubpopInhibit/Cldn_top_sequences.csv"}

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
for treatment in inhib_paths.keys():
    adata.obs[treatment] = np.nan

dot_size=30
for treatment, path in inhib_paths.items():
    target_barcodes = pd.read_csv(path)["sequence"].astype(str).str.strip().tolist()
    adata.obs.loc[adata.obs["collapsedLineages"].isin(target_barcodes), treatment] = adata.obs["collapsedLineages"]
    
    #fig, ax = plt.subplots(1,1, figsize = (5,5)) 
    
   # sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
    #       legend_fontoutline=2)
    #sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
    #sc.pl.umap(adata[adata.obs.treatment=="Control",:],
     #      color=treatment,ax=ax,
      #     legend_loc="none",
       #    title=f"Control: {treatment}",
        #   s=dot_size)
    
    fig, ax = plt.subplots(1,1, figsize = (5,5)) 
    
    sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
    sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
    sc.pl.umap(adata[adata.obs.treatment=="Invasive",:],
           color=treatment,ax=ax,
           legend_loc="none",
           title=f" {treatment}",
           s=dot_size)
    

#%%
adata_sub = adata[adata.obs["leiden"].isin(["9","12","3","10"])]
marker_genes = ["KRT13","CLDN7","RAC1","RHOA"]

fig, ax = plt.subplots(1, 1, figsize=(3, 6))
g = sc.pl.stacked_violin(
    adata_sub,
    var_names="KRT13",
    groupby="leiden",
    order=["3","10","9","12"],
    use_raw=False,
    swap_axes=False,
    cmap="PRGn",
    ax=ax,
    show=False,
    return_fig=True
)

main_ax = g.get_axes()['mainplot_ax']   # access the violin axis
main_ax.set_ylabel("Leiden Cluster", fontsize=12, labelpad=8)
plt.tight_layout()
plt.show()
fig.savefig('../outs/violin_krt13_clusters_v3.png', bbox_inches="tight", dpi=700)


fig, ax = plt.subplots(1,1, figsize = (4,4))
sc.pl.dotplot(
    adata_sub,
    var_names=marker_genes,
    groupby="leiden",
    categories_order=["3","9","10","12"],
    ax=ax,
    use_raw=False,
    standard_scale="var", 
    colorbar_title="Scaled mean expression")

fig.savefig('../outs/dot_inhibitgene_clusters.png', bbox_inches="tight", dpi=700)

# %%
inv_bar=adata.obs['topLins'].value_counts().iloc[0:15].index.tolist()
siKRT13_bar = pd.read_csv("../../targeted/SubpopInhibit/Krt_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()
barcode_col = "collapsedLineages"
cluster_col = "leiden"
cluster_interest = {"9", "12"}
# %% Manual approach for just inv and siKRT13
obs = adata.obs[[barcode_col, cluster_col]].copy()
obs[cluster_col] = obs[cluster_col].astype(str)
obs = obs[obs[cluster_col].isin(cluster_interest)].copy()

def summarize_set(obs_df, barcodes_set, set_name):  
    df = obs_df.copy()
    df["in_set"] = df[barcode_col].isin(barcodes_set)
    # counts of cells in the set per cluster
    counts = (df[df["in_set"]]
              .groupby(cluster_col)
              .size()
              .rename("cells_in_set")
              .reindex(sorted(cluster_interest), fill_value=0))
    # total cells per cluster (denominator)
    totals = (df.groupby(cluster_col)
                .size()
                .rename("total_cells")
                .reindex(sorted(cluster_interest), fill_value=0))
    out = pd.concat([counts, totals], axis=1).reset_index().rename(columns={cluster_col: "cluster"})
    out["fraction_in_set"] = np.where(out["total_cells"]>0, out["cells_in_set"]/out["total_cells"], np.nan)
    out["set"] = set_name
    return out

sum_inv = summarize_set(obs, inv_bar, "Original_IV_barcodes")
sum_siK = summarize_set(obs, siKRT13_bar, "siKRT13_barcodes")

summary = pd.concat([sum_inv, sum_siK], ignore_index=True)
summary

def get_count(df, set_name, cluster):
    x = df[(df["set"]==set_name) & (df["cluster"]==str(cluster))]["cells_in_set"]
    return int(x.values[0]) if len(x) else 0

a = get_count(summary, "Original_IV_barcodes", "9")
b = get_count(summary, "Original_IV_barcodes", "12")
c = get_count(summary, "siKRT13_barcodes", "9")
d = get_count(summary, "siKRT13_barcodes", "12")

table = np.array([[a, b],
                  [c, d]], dtype=int)

oddsratio, pval = fisher_exact(table)
print("2x2 (rows: IV vs siKRT13; cols: clust9, clust12):\n", table)
print(f"Fisher exact p = {pval:.3e}, odds ratio = {oddsratio:.3f}")


sets = ["Inv", "siKRT13"]
clusters = ["Cluster 9", "Cluster 12"]  # x-axis groups inside each set

# Convert to within-set percentages
row_sums = table.sum(axis=1, keepdims=True)
pct = 100.0 * table / row_sums  # rows sum to 100

# Colors 
color_map = {
    "Cluster 9":  "#6A1FB3",
    "Cluster 12": "#B380E0"}
colors = [color_map[cname] for cname in clusters]

# Plot
fig, ax = plt.subplots(figsize=(5.2, 3.6))

x = np.arange(len(sets))
bar_w = 0.36

for j, cname in enumerate(clusters):
    ax.bar(x + (j-0.5)*bar_w, pct[:, j], width=bar_w, label=cname, color=colors[j], edgecolor="black", linewidth=0.6)

# Y axis in percent
ax.set_ylabel("Percentage of cells", fontsize=11)
ax.set_ylim(0, 100)
ax.set_yticks(np.arange(0, 101, 20))
ax.set_yticklabels([f"{t}%" for t in range(0, 101, 20)])

# X axis labels 
ax.set_xticks(x)
ax.set_xticklabels(sets, fontsize=11)

# Legend to the side
leg = ax.legend(title="Subcluster", loc="center left", bbox_to_anchor=(1.02, 0.5), borderaxespad=0.)
plt.setp(leg.get_title(), fontsize=10)

# Style tweaks
ax.spines["right"].set_visible(False)
ax.spines["top"].set_visible(False)

plt.tight_layout()
plt.savefig("../outs/cluster9_vs_12_grouped_sikrt13.png", dpi=700, bbox_inches="tight")
plt.show()
# %% 
krt13_color= {'GAGATATAAATGGACCTTGG':    '#8E00B3', #C
              'TCGGAGCACCTGGATACAGT': '#E4372F',
              'CGTACAGTGCTGTTAGGACG': '#F94100',
              'TTCATTATGTCGGTCAGTCG':    '#5C0189', #B
              'GGGGGCTCAACTTGTAACAG':    '#A80099', #G
              'TGAGCTCAGGAGGTGCACGA':    '#0C9702', #A
              'CAGAGGTGCTAATTAATGGT':    '#EDFF66', #L
              'TTTATTGTTCTCACATTGGT': '#FF6102',
              'ATCGTCCTAACTGCGCTTTA': '#FF802C',
              'GCACGAGTACCAGGGTACAT': '#FF9A4A',
              'TTGGGTTATATGTGCCCTTC': '#FFB166',
              'GCTGACAACCTAGAAAGTAG': '#FFC683',
              'TTTTATAAAGTCATGTCATA': '#FFD9A2',
              'CAGAGGTGCTAATTAATGGT': '#FFECC6'}

fig, ax = plt.subplots(1,1, figsize = (5,5)) 
    
sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Invasive",:],
           color="siKRT13",ax=ax,
           legend_loc="none",
           title="Invasive: siKRT13",
           s=dot_size,
           palette=krt13_color)

fig.savefig('../outs/umap_invasive_krt13_title.png', bbox_inches="tight", dpi=700)

# %%
## Trying to make a function to do this comparison for all treatments
def make_obs(adata, barcode_col, cluster_col, cluster_interest):
    obs = adata.obs[[barcode_col, cluster_col]].copy()
    obs[cluster_col] = obs[cluster_col].astype(str)
    obs = obs[obs[cluster_col].isin(cluster_interest)].copy()
    return obs

def summarize_set(obs_df, barcodes_set, set_name,barcode_col, cluster_col, cluster_interest):  
    df = obs_df.copy()
    df["in_set"] = df[barcode_col].isin(barcodes_set)
    
    # counts of cells in the set per cluster
    counts = (df[df["in_set"]]
              .groupby(cluster_col)
              .size()
              .rename("cells_in_set")
              .reindex(sorted(cluster_interest), fill_value=0))
    
    # total cells per cluster (denominator)
    totals = (df.groupby(cluster_col)
                .size()
                .rename("total_cells")
                .reindex(sorted(cluster_interest), fill_value=0))
    
    out = (pd.concat([counts, totals], axis=1)
             .reset_index()
             .rename(columns={cluster_col: "cluster"}))
    
    out["fraction_in_set"] = np.where(out["total_cells"]>0, 
                                      out["cells_in_set"]/out["total_cells"], np.nan)
    
    out["set"] = set_name
    return out

def summarize_many(obs_df, sets_dict, barcode_col, cluster_col, cluster_interest):
    frames=[]
    for set_name, barcodes in sets_dict.items():
        frames.append(summarize_set(obs_df, barcodes, set_name,
                                    barcode_col, 
                                    cluster_col,
                                    cluster_interest))
    return pd.concat(frames, ignore_index=True)


def make_table(summary_df, sets_order, clusters_order):
    tab = (summary_df.pivot_table(index="set", columns="cluster",
                                  values="cells_in_set", aggfunc="sum")
                      .reindex(index=sets_order, columns=clusters_order, fill_value=0))
    return tab.to_numpy(dtype=int), sets_order, clusters_order

def fisher_table(table):
    return fisher_exact(table) if table.shape==(2,2) else (None, None)
    
def plot_grouped(table, sets, clusters, color_dict=None):
    row_sums= table.sum(axis=1, keepdims=True).astype(float)
    pct= 100.0* table/ np.where(row_sums==0, 1, row_sums)
    
    fig, ax= plt.subplots(figsize=(5.2, 3.6))
    x= np.arange(len(sets))
    bar_w= 0.36 if len(clusters)==2 else 0.8/len(clusters)
    
    for j, cname in enumerate(clusters):
        color=color_dict.get(cname, None) if color_dict else None
        ax.bar(x + (j-(len(clusters)-1)/2)*bar_w, pct[:, j], 
               width=bar_w, label=f"Cluster {cname}",
               color=color, edgecolor="black", 
               linewidth=0.6)
    
    ax.set_ylabel("Percentage of cells", fontsize=11)
    ax.set_ylim(0, 100)
    ax.set_yticks(np.arange(0, 101, 20))
    ax.set_yticklabels([f"{t}%" for t in range(0, 101, 20)])
    ax.set_xticks(x)
    ax.set_xticklabels(sets, fontsize=11)
    ax.legend(title="Subcluster", loc="center left", 
              bbox_to_anchor=(1.02, 0.5), borderaxespad=0)
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)
    plt.tight_layout()
    return fig


# %%
color_dict_mega2 = {
    "9": "#6A1FB3",
    "12": "#B380E0"}
color_dict_mega1 = {
    "3": "#0B9F03",
    "10": "#41E65F"}

siKRT13_bar = pd.read_csv("../../targeted/SubpopInhibit/Krt_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()

#Mega 2
barcode_col="collapsedLineages"
cluster_col="leiden"
cluster_interest={"9", "12"}
sets_order     = ["Original IV", "siKRT13"]
clusters_order = ["9", "12"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "siKRT13": siKRT13_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, siKRT13; cols: 9, 12):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


krt13_mega2=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega2)

# %%
#Mega 1
cluster_interest={"3", "10"}
sets_order     = ["Original IV", "siKRT13"]
clusters_order = ["3", "10"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "siKRT13": siKRT13_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, siKRT13; cols: 3, 10):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


krt13_mega1=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega1)
# %%
RhoA_bar = pd.read_csv("../../targeted/SubpopInhibit/Rhoa_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()
cluster_interest={"9", "12"}
sets_order     = ["Original IV", "RhoA"]
clusters_order = ["9", "12"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "RhoA": RhoA_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, RhoA; cols: 9, 12):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


rhoA_mega2=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega2)

cluster_interest={"3", "10"}
sets_order     = ["Original IV", "RhoA"]
clusters_order = ["3", "10"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "RhoA": RhoA_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, RhoA; cols: 3, 10):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


rhoA_mega1=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega1)
# %%
Rac_bar = pd.read_csv("../../targeted/SubpopInhibit/Rac_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()
cluster_interest={"9", "12"}
sets_order     = ["Original IV", "RAC1"]
clusters_order = ["9", "12"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "RAC1": Rac_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, RAC1; cols: 9, 12):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


rac_mega2=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega2)

cluster_interest={"3", "10"}
sets_order     = ["Original IV", "RAC1"]
clusters_order = ["3", "10"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "RAC1": Rac_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, RAC1; cols: 3, 10):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


rac_mega1=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega1)
# %%
siCldn7_bar = pd.read_csv("../../targeted/SubpopInhibit/Cldn_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()
cluster_interest={"9", "12"}
sets_order     = ["Original IV", "siCLDN7"]
clusters_order = ["9", "12"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "siCLDN7": siCldn7_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, siCLDN7; cols: 9, 12):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


cldn7_mega2=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega2)

cluster_interest={"3", "10"}
sets_order     = ["Original IV", "siCLDN7"]
clusters_order = ["3", "10"]

obs_df= make_obs(adata, barcode_col, cluster_col, cluster_interest)

summary = summarize_many(obs_df,
                         sets_dict={
                             "Original IV": inv_bar,
                             "siCLDN7": siCldn7_bar},
                         barcode_col=barcode_col,
                         cluster_col=cluster_col,
                         cluster_interest=cluster_interest)



table,sets,clusters= make_table(summary, 
                                sets_order=sets_order, 
                                clusters_order=clusters_order)
odds, p = fisher_table(table)
print("2x2 table (rows: Original IV, siCLDN7; cols: 3, 10):\n", table)
print("Fisher exact (odds ratio, p-value):", odds, p)


cldn7_mega1=plot_grouped(table, sets, clusters,
                     color_dict=color_dict_mega1)


# %%
def _col_vec_from(adata, gene, layer=None, use_raw=None):
    if layer is not None:
        j = adata.var_names.get_loc(gene)
        col = adata.layers[layer][:, j]
        return col.toarray().ravel() if sp.issparse(col) else np.asarray(col).ravel()
    if (use_raw is None or use_raw) and (adata.raw is not None) and (gene in adata.raw.var_names):
        col = adata.raw[:, gene].X
        return col.toarray().ravel() if sp.issparse(col) else np.asarray(col).ravel()
    j = adata.var_names.get_loc(gene)
    col = adata.X[:, j]
    return col.toarray().ravel() if sp.issparse(col) else np.asarray(col).ravel()

def matrixplot_tables_like_scanpy(adata, genes, groupcol, categories_order=None, layer=None, use_raw=None):
    if categories_order is None:
        categories_order = list(pd.Index(adata.obs[groupcol].unique()))
    rows = []
    for g in genes:
        for cat in categories_order:
            a = adata[adata.obs[groupcol] == cat]
            x = _col_vec_from(a, g, layer=layer, use_raw=use_raw)
            rows.append({"gene": g, groupcol: cat, "mean": float(np.nanmean(x))})
    long = pd.DataFrame(rows)
    mean_wide = long.pivot(index="gene", columns=groupcol, values="mean").reindex(index=genes, columns=categories_order)
    # per-gene min–max scaling (standard_scale="var")
    gmin = mean_wide.min(axis=1)
    gmax = mean_wide.max(axis=1)
    scaled = (mean_wide.sub(gmin, axis=0)).div((gmax - gmin).replace(0, np.nan), axis=0).fillna(0.0)
    return mean_wide, scaled

marker_genes = ["KRT13", "CLDN7", "RAC1", "RHOA"]  # your list
cats = ['PT-1','Inv-1','PT-2','Inv-2','Non-Inv'] # your order
adataTest = adata[adata.obs['superClusters'].isin(['0,1,2','3,10','4,5,7','9,12','8'])]
mean_tbl, scaled_tbl = matrixplot_tables_like_scanpy(
    adataTest, marker_genes, groupcol="invasive_group",
    categories_order=cats,
    layer=None,
    use_raw=None)
print(scaled_tbl.round(3))
# %%
cats=['3','10','9','12']
mean_tbl, scaled_tbl = matrixplot_tables_like_scanpy(
    adata, marker_genes, groupcol="leiden",
    categories_order=cats,
    layer=None,
    use_raw=None)
print(scaled_tbl.round(3))
print(mean_tbl.round(3))

# %%
Rac_bar = pd.read_csv("../../targeted/SubpopInhibit/Rac_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()
RhoA_bar = pd.read_csv("../../targeted/SubpopInhibit/Rhoa_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()
siCldn7_bar = pd.read_csv("../../targeted/SubpopInhibit/Cldn_top_sequences.csv")["sequence"].astype(str).str.strip().tolist()
# %%

rac_color={'GAGATATAAATGGACCTTGG':    '#8E00B3', #C
 'TTTATTGTTCTCACATTGGT':'#FF6102',
 'GCGACTTTAGGCGTGTATGG':    "#038296",
 'TGAGCTCAGGAGGTGCACGA':    '#0C9702', #A
 'TTCATTATGTCGGTCAGTCG':    '#5C0189', #B
 'CGGCTGTTTCCGTTTCTAAT':    "#129D87",
 'GCTGACAACCTAGAAAGTAG':    '#FFC683',
 'TCGGAGCACCTGGATACAGT':    '#E4372F',
 'CTCTACTCCTTGATCTACCG':    "#26A069",
 'CGTACAGTGCTGTTAGGACG':    '#F94100',
 'TTGGGTTATATGTGCCCTTC':    '#FFB166',
 'AAATGCAGTTAATCCAAAGG':    '#03D85F', #F
 'AACAGCGGCATCTTGTAACG':    "#3CA056",
 'GTTTTTACTTGCAGGGTAAA':    "#4259A5",
 'ATCGTCCTAACTGCGCTTTA':    '#FF802C',
 'ATGTCTGTTATCATACTTGA':    "#9D1229",
 'TTTTATAAAGTCATGTCATA':    '#FFD9A2' }

rhoa_color={'GAGATATAAATGGACCTTGG':    '#8E00B3', #C
 'TTTATTGTTCTCACATTGGT':    '#FF6102',
 'TTGGGTTATATGTGCCCTTC':    '#FFB166',
 'TGAGCTCAGGAGGTGCACGA':    '#0C9702', #A
 'TCGGAGCACCTGGATACAGT':    '#E4372F',
 'CCGGTTGATGATCTTAATAG':    "#A0265D",
 'TTCATTATGTCGGTCAGTCG':    '#5C0189', #B
 'GTTTTTACTTGCAGGGTAAA': "#4259A5",
 'CGTACAGTGCTGTTAGGACG': '#F94100'}

cldn7_color={'TTTATTGTTCTCACATTGGT':'#FF6102',
 'GAGATATAAATGGACCTTGG':    '#8E00B3', #C
 'TGAGCTCAGGAGGTGCACGA':    '#0C9702', #A
 'CGTACAGTGCTGTTAGGACG':    '#F94100',
 'TTGGGTTATATGTGCCCTTC':    '#FFB166',
 'TCCAGGTCTAGTGGGGTCTT':    '#A03C87',
 'TTCATTATGTCGGTCAGTCG':    '#5C0189', #B
 'TCGGAGCACCTGGATACAGT':    '#E4372F',
 'GGGGGCTCAACTTGTAACAG':    '#A80099'} #G

krt13_color= {'GAGATATAAATGGACCTTGG':    '#8E00B3', #C
              'TCGGAGCACCTGGATACAGT': '#E4372F',
              'CGTACAGTGCTGTTAGGACG': '#F94100',
              'TTCATTATGTCGGTCAGTCG':    '#5C0189', #B
              'GGGGGCTCAACTTGTAACAG':    '#A80099', #G
              'TGAGCTCAGGAGGTGCACGA':    '#0C9702', #A
              'CAGAGGTGCTAATTAATGGT':    '#EDFF66', #L
              'TTTATTGTTCTCACATTGGT': '#FF6102',
              'ATCGTCCTAACTGCGCTTTA': '#FF802C',
              'GCACGAGTACCAGGGTACAT': '#FF9A4A',
              'TTGGGTTATATGTGCCCTTC': '#FFB166',
              'GCTGACAACCTAGAAAGTAG': '#FFC683',
              'TTTTATAAAGTCATGTCATA': '#FFD9A2',
              'CAGAGGTGCTAATTAATGGT': '#FFECC6'}

fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Invasive",:],
           color="siKRT13",ax=ax,
           legend_loc="none",
           title=f"Invasive: siKRT13",
           s=dot_size,
           palette=krt13_color)
#fig.savefig('../outs/umap_invasive_krt13_untitle.png', bbox_inches="tight", dpi=300)

fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Invasive",:],
           color="siCLDN7",ax=ax,
           legend_loc="none",
           title=f"Invasive: siCLDN7",
           s=dot_size,
           palette=cldn7_color)
fig.savefig('../outs/umap_invasive_cldn7.png', bbox_inches="tight", dpi=300)

fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Invasive",:],
           color="RhoA",ax=ax,
           legend_loc="none",
           title=f"Invasive: RhoA",
           s=dot_size,
           palette=rhoa_color)
fig.savefig('../outs/umap_invasive_rhoa.png', bbox_inches="tight", dpi=300)

fig, ax = plt.subplots(1,1, figsize = (5,5)) 
sc.pl.umap(adata, color="leiden",legend_loc="on data", show=False,s=dot_size, ax=ax,
           legend_fontoutline=2)
sc.pl.umap(adata, show=False, ax=ax, s=dot_size)
sc.pl.umap(adata[adata.obs.treatment=="Invasive",:],
           color="Rac1",ax=ax,
           legend_loc="none",
           title=f"Invasive: Rac1",
           s=dot_size,
           palette=rac_color)
fig.savefig('../outs/umap_invasive_rac1.png', bbox_inches="tight", dpi=300)

# %%
