# %%
from pathlib import Path

import altair as alt
import pandas as pd

# alt.data_transformers.disable_max_rows()

# %%
def read_data(path):
    df = pd.read_csv(path, sep="\t", names=["read_info", "umi", "cell", "lineage"])
    df["sample"] = path.name.split("_")[0]
    return df


# %%
df = pd.concat(
    [read_data(path) for path in (Path.cwd().parent / "data/outs").iterdir()]
)
df.to_csv("../data/combined-counts.tsv", sep="\t", index=False)

# TODO: sort on cells we keep
# %%
df.nunique()
# %%
# source = df.groupby(['sample']).agg({'umi':'count'}).reset_index()


def plot_totals(df, y):
    source = df.groupby(["sample"]).agg({y: "nunique"}).reset_index()
    chart = (
        alt.Chart(source)
        .mark_bar()
        .encode(
            x="sample",
            y=alt.Y(y, title=f"total {y} count"),
        )
    )
    return chart


alt.hconcat(*[plot_totals(df, y) for y in ["umi", "cell", "lineage"]])
# %%
df["length"] = df["lineage"].str.len()
# %%
source = df.groupby(["length"]).agg({"read_info": "count"}).reset_index()
alt.Chart(source).mark_bar().encode(
    x="length:N",
    y="read_info",
)
# %%
print(df["length"].value_counts() / df["length"].value_counts().sum())
# %%
def collapse_lineages(df):
    df["lineage"] = df["lineage"].str.replace(r"(?<=;)(.*?)(?=;)", ";")
    return df


# %%
def collapse_lineages(reference_list, to_collapse):
    """Simple matching with full length reads"""
    collapse_map = {}
    for sm_lin in to_collapse:
        for full_lin in reference_list:
            if sm_lin in full_lin:
                collapse_map[sm_lin] = full_lin

    return collapse_map


# %%
reference_list = sorted(list(df.query("length==20")["lineage"].unique()))
to_collapse = sorted(list(df.query("length!=20")["lineage"].unique()))
collapse_map = collapse_lineages(reference_list, to_collapse)
# %%
df["collapsed_lineage"] = df["lineage"].map(collapse_map)
df.loc[df["length"] == 20, "collapsed_lineage"] = df.loc[df["length"] == 20, "lineage"]
# %%
print("Percent of sublength lineages remaining following collapsing")
df.query("collapsed_lineage!=collapsed_lineage")["length"].value_counts() / df.query(
    "length!=20"
)["length"].value_counts()
# %%
df_uncollapsed = df.copy()
df = df.query("collapsed_lineage!=None")[
    ["umi", "cell", "sample", "collapsed_lineage"]
].rename(columns={"collapsed_lineage": "lineage"})
# %%
alt.hconcat(
    *[plot_totals(df, y) for y in ["umi", "cell", "lineage"]],
    title="N20 Lineage totals",
)
# %%
df.head()
# %%
df = (
    df.groupby(["sample", "cell", "lineage"])["umi"]
    .size()
    .rename("n_umi")
    .reset_index()
)
# %%
# double check the validitiy/need for this plot
source = df.groupby(["sample"])["n_umi"].value_counts().rename("n_cells").reset_index()
alt.Chart(source).mark_bar().encode(
    x=alt.X("n_umi"), y=alt.Y("sum(n_cells)"), color="sample"
).interactive()

# %%
source = (
    df.groupby(["sample", "cell"])
    .agg({"lineage": "nunique"})
    .reset_index()
    .groupby("sample")["lineage"]
    .value_counts()
    .rename("n_cell")
    .reset_index()
)
alt.Chart(source).mark_bar().encode(
    x="lineage:N", y=alt.Y("n_cell", title="total cells"), color="sample"
)
# %%
df = df.merge(
    df.groupby(["sample", "cell"])["n_umi"].max().rename("max_umi").reset_index(),
    how="left",
    on=["sample", "cell"],
)
# %%
df["percent_umi"] = df["n_umi"] / df["max_umi"] * 100
# %%
df["percent_umi"]
# %%
source = (
    df.groupby(["sample"])["percent_umi"]
    .value_counts()
    .rename("n_percent_umi")
    .reset_index()
)
alt.Chart(source).mark_bar().encode(
    x=alt.X("percent_umi"), y=alt.Y("n_percent_umi"), color="sample"
)

# %%
