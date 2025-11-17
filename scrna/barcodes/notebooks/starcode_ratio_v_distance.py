# %% [markdown]
# # Starcode Clustering Decision
#
# %%
from pathlib import Path

import altair as alt
import pandas as pd

# %%
DATADIR = Path.cwd().parent / "data"
# %%

allow_list = pd.read_csv(DATADIR / "allowlist.txt", names=["lineages"])
# %%
star_out = pd.read_csv(DATADIR / "cluster" / "ratio_v_distance.csv")
# %%
def read_star_out(filename):
    df = pd.read_csv(filename, names=["centroid", "count"], sep="\t")
    s = filename.name.split(".")
    df["ratio"], df["distance"] = int(s[1]), int(s[2])
    return df


# %%
centroids = pd.concat(
    [
        read_star_out(filename)
        for filename in (DATADIR / "cluster" / "centroids").iterdir()
    ]
)
# %%
centroids.head()

# %%
def get_overlap(centroids, r, d):
    centroid_set = set(centroids.query("ratio==@r & distance==@d")["centroid"])
    return len(centroid_set.intersection(set(allow_list["lineages"]))), len(
        centroid_set
    )


# %%
ratios = []
distances = []
overlaps = []
n_centroids = []

for ratio in range(2, 9):
    for distance in range(1, 9):
        ratios.append(ratio)
        distances.append(distance)
        overlap_size, centroid_size = get_overlap(centroids, ratio, distance)
        overlaps.append(overlap_size)
        n_centroids.append(centroid_size)

overlap_df = pd.DataFrame(
    {
        "ratio": ratios,
        "distance": distances,
        "overlap": overlaps,
        "n_centroids": n_centroids,
    }
)
# %%
overlap_df.head()

# %%
base = alt.Chart(overlap_df).encode(
    x=alt.X("ratio:O"),
    y=alt.Y("distance:O"),
)
rect = base.mark_rect().encode(color=alt.Color("overlap"))
text = base.mark_text().encode(
    text=alt.Text("n_centroids"),
    color=alt.condition(
        alt.datum["n_centroids"] < 280, alt.value("black"), alt.value("white")
    ),
)
(rect + text).properties(width=400, height=400, title="Total Centroids").save(
    "tmp.svg", method="node"
)
# %%
