# %%
# # Collapsing <19bp Lineages
# %%
from pathlib import Path

import altair as alt
import pandas as pd

# %%
DATADIR = Path.cwd().parent / "data"
FIGDIR = Path.cwd().parent / "outs"
# %%
raw = pd.read_csv(DATADIR / "combined-raw-counts.tsv", sep="\t")
# %%
raw["lineage_length"] = raw["lineage"].str.len()
# %%
# first we will deduplicate the data to remove PCR bias
df = raw.drop_duplicates(subset=["sample", "cell", "umi", "lineage"]).drop(
    columns="read_info"
)
# %%
# now we will collapse the lineages
cell_ref_lineage_map = (
    raw.query("lineage_length>=19")
    .groupby(["sample", "cell"])
    .agg({"lineage": "unique"})
    .to_dict()["lineage"]
)
# %%
def collapse_lineages(lineage, ref_lineages, len_cutoff):
    if len(lineage) >= len_cutoff:
        return lineage

    elif ref_lineages is None:
        return "fail"

    for candidate in ref_lineages:
        if lineage in candidate:
            return candidate

    return "fail"


# %%
df["lineage_collapsed"] = df.apply(
    lambda row: collapse_lineages(
        row["lineage"], cell_ref_lineage_map.get((row["sample"], row["cell"]), None), 20
    ),
    axis=1,
)
# %%

df.query('lineage_collapsed!="fail"').to_csv(
    DATADIR / "combined-collapsed-counts.tsv", sep="\t"
)

# %%
(DATADIR / "cluster").mkdir(exist_ok=True)

df.query('lineage_collapsed!="fail"')["lineage_collapsed"].sort_values().to_csv(
    DATADIR / "cluster" / "lineages.txt", index=False, header=False
)
# %%
to_collapse = df.query("lineage_length<19").shape[0]
uncollapsed = df.query('lineage_collapsed=="fail"').shape[0]

print(f"Of the sub-19 bp lineages we collapse {(1-uncollapsed/to_collapse)*100:.2f} %")

# %%
# %%
# of the failures to collapse how many are from each sample

source = (
    df.query('lineage_collapsed=="fail"')
    .groupby(["sample"])
    .agg(counts=("lineage_length", "value_counts"))
    .reset_index()
)

alt.Chart(source, title="Uncollapsed Samples").mark_bar().encode(
    x="counts",
    y=alt.Y("lineage_length:N", sort="-y"),
    facet=alt.Facet("sample", columns=2, title=None),
).properties(width=200, height=100).configure_title(
    anchor="middle",
)

# %%
# lets find out how many 19 bp lineages are "in" the 20 bp lineages

nineteenbp = sorted(list(df.loc[df["lineage_length"] == 19, "lineage"].unique()))
twentybp = sorted(list(df.loc[df["lineage_length"] == 20, "lineage"].unique()))
# %%
matches = 0
for lin in nineteenbp:
    for ref in twentybp:
        if lin in ref:
            matches += 1
# %%
print(f"Total Reference Lineages: {len(twentybp)}")
print(f"Total 19bp lineages: {len(nineteenbp)}")
print(f"Total 'matches': {matches}")


# %%


# %%

# %%

# %%

# %%

# %%

# %%

# %%

# %%

# %%

# %%%%%%%%%%%%
small_lin = df.query("lineage_length<19").copy()
# %%

small_lin["collapsed_length"] = small_lin["lineage_collapsed"].str.len()
# %%
small_lin["collapsed_length"].value_counts()
# %%
small_lin.query('lineage_collapsed=="fail"')
# %%
len(df.query("lineage_length==19")["lineage"].unique())
# %%
