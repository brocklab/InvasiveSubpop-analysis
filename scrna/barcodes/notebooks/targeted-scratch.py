# %%
import altair as alt
import pandas as pd

# %%
df = pd.read_csv("../data/targeted-sequencing-combined-unfiltered.tsv", sep="\t")
df.head()
# df = df.query("cpm > 50")
# %%
lineages = df["lineage"].to_list()
df["short"] = df["lineage"].str[-10:]
# %% # %%
df.nunique()
# %%
lin_totalcpm_map = df.groupby(["lineage"])["cpm"].sum().to_dict()
df["total_cpm"] = df["lineage"].map(lin_totalcpm_map)
df["percent_total_cpm"] = df["total_cpm"] / df["total_cpm"].sum() * 100
# %%


# %%
scrna = pd.read_csv("../data/combined-counts.tsv", sep="\t")
scrna["length"] = scrna["lineage"].str.len()
scrna = scrna.query("length==20")

# %%
scrna.head()
unique_scrna = set(scrna["lineage"].to_list())
len(unique_scrna)
# %%
len(set(df["lineage"].to_list()).intersection(unique_scrna))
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
# %%
# %%


df.head()

# %%

tmp = df.groupby(["lineage"])["cpm"].sum().reset_index()
tmp["percent_total_cpm"] = tmp["cpm"] / tmp["cpm"].sum() * 100
# %%
tmp.head()
tmp.to_csv("reads-with-pct.tsv", sep="\t", index=False)

# %%
# %
#
#
#
#
#
#
#
#
#
# %%
df = pd.read_csv("../reads.txt", names=["lineage", "total_cpm"])
# %%
lineages = []
for lin, cpm in zip(df["lineage"].to_list(), df["total_cpm"].to_list()):
    print(lin, cpm)
    lineages.extend([lin] * int(round(cpm, 0)))
# %%
len(lineages)
# %%
pd.Series(lineages).to_csv("../reads-starcode.txt", index=False)
# %%
