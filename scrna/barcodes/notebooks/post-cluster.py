# %% [markdown]
# # Assessing Cluster Efficacy
#
# %%
from pathlib import Path

import altair as alt
import numpy as np
import pandas as pd

# %%
DATADIR = Path.cwd().parent / "data"
OUTSDIR = Path.cwd().parent / "outs" / "postcluster"
OUTSDIR.mkdir(exist_ok=True)
# %%
collapsed = pd.read_csv(DATADIR / "combined-collapsed-counts-len17.tsv", sep="\t")
# %%
collapsed.head()
# %%
centroids = pd.read_csv(
    DATADIR / "cluster" / "clustered-lineages.r3d3.tsv",
    sep="\t",
    names=["centroid", "counts", "obs"],
    usecols=[0, 2],
)
# %%
centroids["obs"] = centroids["obs"].str.split(",")
# %%
centroids = centroids.explode("obs")
# %%
clustered = collapsed.merge(
    centroids, how="left", left_on="lineage_collapsed", right_on="obs"
).drop(columns="obs")
# %%
clustered.head()
# %%
print("pre-collapse lengths")
print(clustered["lineage_length"].value_counts().to_markdown())

print("What were the lengths pre-clustering")
print(clustered["lineage_collapsed"].str.len().value_counts().to_markdown())
print("What are the lengths post-clustering?")
print(clustered["centroid"].str.len().value_counts().to_markdown())
# %%

clustered.head()
# %%
unique_lineages = (
    clustered.groupby(["umi", "cell", "sample"])
    .agg(unique_lineages=("centroid", "nunique"))
    .reset_index()
)
# %%
# drop non-unique umi-cell-sample's i.e. with multiple lineages
unique_cell_umi = clustered.merge(
    unique_lineages, how="inner", on=["umi", "cell", "sample"]
).query("unique_lineages==1")
# %%

lin_per_cell = (
    unique_cell_umi.groupby(["cell", "sample"])
    .agg(n_lineages=("centroid", "nunique"))
    .groupby("sample")
    .value_counts()
    .reset_index(name="count")
)
# %%
alt.Chart(lin_per_cell, title="Lineages per cell").mark_bar().encode(
    x="sample",
    y=alt.Y("sum(count)", stack="normalize", title="proportion of total cells"),
    color=alt.Color("n_lineages:O", sort="-color"),
).properties(width=300, height=200, title="Lineages per cell")
# %%

umi_per_cell = (
    unique_cell_umi.groupby(["sample", "cell", "centroid"])
    .agg(n_umis=("umi", "count"))
    .groupby("sample")
    .value_counts()
    .reset_index(name="count")
)
# %%
alt.Chart(umi_per_cell).mark_bar().encode(
    x=alt.X("count"),
    y=alt.Y("n_umis", bin=alt.Bin(maxbins=10)),
    facet=alt.Facet("sample", columns=2),
).properties(width=100, height=100)
# %%

# %%


df = (
    unique_cell_umi.groupby(["sample", "cell", "centroid"])
    .agg(n_umis=("umi", "count"))
    .reset_index()
    .rename(columns={"centroid": "lineage"})
)

# %%

df = df.merge(
    df.groupby(["sample", "cell"])
    .agg(max_n_umis=("n_umis", "max"), total_n_umis=("n_umis", "sum"))
    .reset_index(),
    on=["sample", "cell"],
)
df["pct_max_n_umis"] = df["n_umis"] / df["max_n_umis"] * 100
df["pct_total_umis"] = df["n_umis"] / df["total_n_umis"] * 100
# %%
df["pct_max_n_umis"].value_counts().sort_index(ascending=False)

# %%
source = (
    df.groupby(["cell", "sample"])
    .agg(unique_lineages=("lineage", "nunique"), mean_n_umis=("n_umis", "mean"))
    .reset_index()
    .groupby(["sample", "unique_lineages", "mean_n_umis"])["cell"]
    .nunique()
    .reset_index()
)

# %%
alt.Chart(source).mark_point().encode(
    x="unique_lineages", y="mean_n_umis", size="cell", color="sample"
)
# %%

source = (
    df.groupby(["sample", "cell", "max_n_umis"])["lineage"]
    .nunique()
    .reset_index(name="n_unique_lineages")
    .groupby(["sample", "max_n_umis", "n_unique_lineages"])
    .size()
    .reset_index(name="cell")
)

# %%
alt.Chart(source).mark_point().encode(
    x="n_unique_lineages", y="max_n_umis", size="cell", color="sample"
)
# %%
# how does the number of lineages change with increasing umi cutoff


def apply_umi_cutoff(df, umi_cutoff):
    cutoff_df = (
        df.query("n_umis>@umi_cutoff")
        .groupby(["sample"])["lineage"]
        .nunique()
        .reset_index()
    )
    cutoff_df["cutoff"] = umi_cutoff
    return cutoff_df


cutoff_df = pd.concat([apply_umi_cutoff(df, cutoff) for cutoff in range(0, 55, 5)])

# %%
alt.Chart(cutoff_df).mark_bar().encode(
    x=alt.X("cutoff:O", title="umi cutoff"),
    y=alt.Y("sum(lineage)", title="unique lineages"),
    color="sample",
)

# %%
pd.cut(df["pct_max_n_umis"], bins=10)
# %%
df[["pct_max_n_umis", "max_n_umis"]].hist(bins=20)
# %%
# total number of unique lineages remaining
def uniq_col(df, col):
    return df[col].nunique()


for cutoff in np.arange(0, 100, 5):
    print(f"Cutoff: {cutoff:.2f}", end=" > ")
    tmp = df.query("pct_max_n_umis>@cutoff")
    print(f'Lineages: {uniq_col(tmp,"lineage")}', end=" | ")
    print(f'Cells: {tmp["cell"].nunique()}')
# %%


# %% [markdown]
# ## Doublet-Ish
# what are the lineage "doublets,triplets" etc. and how common are they in multiple cell/samples
# %%
pct_umi_cutoff = 30


possible_multiplets = (
    df.query("pct_total_umis>@pct_umi_cutoff")
    .groupby(["sample", "cell", "max_n_umis", "total_n_umis"])
    .agg(
        lineages=("lineage", tuple),
        n_lineages=("lineage", "nunique"),
        n_umis=("n_umis", tuple),
    )
    .query("n_lineages==2")  # .query("n_lineages>1")
    .reset_index()
)
# %%
possible_multiplets.groupby("sample")["cell"].nunique()

# %%
possible_multiplets.head()

possible_multiplets["umi_diff"] = possible_multiplets["n_umis"].apply(
    lambda x: abs(x[0] - x[1])
)

# %%
alt.Chart(possible_multiplets).mark_point().encode(
    x="max_n_umis", y="total_n_umis", color="umi_diff:Q"
)


# %%
alt.Chart(possible_multiplets).mark_bar().encode(
    x="n_lineages:O", y="count(n_lineages)", color="sample"
)
# %%
# how common are each of the multiplets?
possible_multiplets.groupby("lineages").agg(
    samples=("sample", "unique"), cells=("cell", "nunique")
)["cells"].value_counts().sort_index()
# %%

# total_umi_cutoff = 40

cell_cutoff = 10
sample_cutoff = 2


def filter_multiplets(multi_df, total_umi_cutoff, cell_cutoff, sample_cutoff):
    multi_df = multi_df.merge(
        multi_df.groupby("lineages")
        .agg(
            samples=("sample", "unique"),
            cells=("cell", "nunique"),
            n_samples=("sample", "nunique"),
        )
        .reset_index(),
        on="lineages",
    )

    # return multi_df.query("cells>@cell_cutoff | total_n_umis > @total_umi_cutoff")
    return multi_df.query("n_samples>=@sample_cutoff | cells>=@cell_cutoff")


filtered = filter_multiplets(possible_multiplets, 40, 10, 2)
# %%
filtered.shape
# %%
possible_multiplets
# %%
filtered
# possible_multiplets.groupby("lineages").agg(
# n_samples=("sample", "nunique"), samples=("sample", 'unique')
# ).sort_values(by='n_samples',ascending=False)
# %%

alt.Chart(filtered).mark_point().encode(
    x="cells",
    y="total_n_umis",
    # size="total_n_umis":w
    color="n_samples:N",
)
# %%
filtered
# %%
df.query("pct_total_umis>@pct_umi_cutoff")

# %%
df.shape
# %%
filtered["lineages"].nunique()
# %%
df["lineage"].nunique()
# %%
# %%
df["lineage"][0]
# %%
def lin_to_number(lineage):
    base_to_num = {"A": "1", "T": "2", "C": "3", "G": "0"}
    num = []
    for base in lineage:
        num.append(base_to_num[base])
    return "".join(num)


lin_to_number(df["lineage"][0])

# %%
from hashlib import blake2b


def create_lineage_hash_map(lineages):
    hash_map = {}
    for lin in lineages:
        hash_map[lin] = blake2b(lin.encode(), digest_size=2).hexdigest().upper()
    return hash_map


# %%

hash_map = create_lineage_hash_map(df["lineage"].unique())
# %%
hash_map
# %%
df["linID"] = df["lineage"].map(hash_map)
# %%
df.head()
# %%
filtered
# %%
keep = df.query("pct_total_umis>=@pct_umi_cutoff")[["sample", "cell", "lineage"]]
# %%
keep["linID"] = keep["lineage"].map(hash_map)
# %%
filtered = filtered[["sample", "cell", "lineages"]].rename(
    columns={"lineages": "lineage"}
)
# %%
filtered["linID"] = filtered["lineage"].apply(
    lambda lins: f"{hash_map[lins[0]]}+{hash_map[lins[1]]}"
)

# %%
filtered.head()
# %%
final = pd.concat([keep, filtered])
# %%
final.head()
# %%
final.to_csv(DATADIR / "sample-cell-lineage-linID.csv", index=False)

# %%
