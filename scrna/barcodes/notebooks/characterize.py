# %% [markdown]
# # Initial Characterization

# %%
from pathlib import Path

import altair as alt
import pandas as pd

# %%
DATADIR = Path.cwd().parent / "data"
FIGDIR = Path.cwd().parent / "outs"

# %%
df = pd.read_csv(DATADIR / "combined-raw-counts.tsv", sep="\t")
# %%
df.head()
# %%
df.shape
# %%
df.nunique()
# %%
df.groupby("sample").count()
# %%
# plot unique values per column
charts = []
source = df.groupby("sample").nunique().reset_index()
for col in source.columns[1:]:
    charts.append(
        alt.Chart(source, title=col)
        .mark_bar()
        .encode(
            x=alt.X("sample:O"),
            y=alt.Y(col, title=None),
            color=alt.Color("sample:N", legend=None),
        )
    )
alt.hconcat(*charts)
# %%
df["lineage_length"] = df["lineage"].str.len()
# %%
source = (
    df.groupby("sample")
    .agg({"lineage_length": "value_counts"})
    .rename(columns={"lineage_length": "count"})
    .reset_index()
)
alt.Chart(source).mark_bar().encode(
    alt.X("lineage_length:O"),
    alt.Y("count", title="Count"),
    color=alt.Color("sample:N"),
)
# %%
# how many of the total detected umis are less than 20?
# deduplicate reads using umi -> are there cell/umi's with different lineages?
df.groupby("umi")["sample"].nunique().value_counts()
# %%
umi_cell_samples = (
    df.groupby(["umi", "cell"]).agg({"sample": ["unique", "nunique"]}).reset_index()
)
umi_cell_samples.columns = ["umi", "cell", "samples", "n_samples"]
# %%
umi_cell_samples.query("n_samples > 1")
# %%
# how many how many cell/umi's contain more than one lineage?
df.groupby(["cell", "umi", "sample"]).agg({"lineage": "nunique"}).value_counts()
# %%
# Is this lower with full length lineages?
df.query("lineage_length == 20").groupby(["cell", "umi", "sample"]).agg(
    {"lineage": "nunique"}
).value_counts()
# %%
