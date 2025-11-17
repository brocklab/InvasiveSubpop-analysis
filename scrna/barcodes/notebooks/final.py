# %% [markdown]
# # Final Barcode Abundance Analysis
# %%
from pathlib import Path

import altair as alt
import pandas as pd
from altair_theme import register_theme

# %%
DATADIR = Path.cwd().parent / "data"
OUTSDIR = Path.cwd().parent / "outs" / "final"
OUTSDIR.mkdir(exist_ok=True, parents=True)

register_theme()
# %%
df = pd.read_csv(DATADIR / "sample-cell-lineage-linID.csv")
# %%
df.head()
# %%
# %% [markdown]
# Unique cells and lineages in each sample
# %%
print(
    df.groupby("sample")
    .agg(cells=("cell", "nunique"), lineages=("linID", "nunique"))
    .to_markdown()
)

# %% [markdown]
# %% Let's turn cells into a nominal value to simplfy our data
df = (
    df.groupby(["sample", "lineage", "linID"])["cell"]
    .nunique()
    .reset_index(name="cells")
)
# %%
sample_total_cells = df.groupby("sample")["cells"].sum().to_dict()
df["total_cells"] = df["sample"].map(sample_total_cells)
df["pct_total_cells"] = df["cells"] / df["total_cells"] * 100
# %%
surv_samples = ["A4", "A6", "C2", "C3"]
surviving_lineages = df.query("sample == @surv_samples")["linID"].to_list()
df["surv"] = df["linID"].apply(lambda lin: 1 if lin in surviving_lineages else 0)

# %%
base = alt.Chart(df.query("surv==1")).encode(x="sample", y="linID")

heatmap = base.mark_rect().encode(color="pct_total_cells")
text = base.mark_text().encode(
    text=alt.Text("pct_total_cells", format=".2f"),
    color=alt.condition(
        alt.datum["pct_total_cells"] < 25, alt.value("black"), alt.value("white")
    ),
)

(heatmap + text)
# %%

# %%

# %%
