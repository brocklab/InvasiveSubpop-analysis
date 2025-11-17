from pathlib import Path

import altair as alt
import numpy as np
import pandas as pd

DATADIR = Path.cwd() / "data"
OUTSDIR = Path.cwd() / "outs" / "postcluster"
[_.mkdir(exist_ok=True, parents=True) for _ in [DATADIR, OUTSDIR]]


def show_lengths(clustered):
    print("pre-collapse lengths")
    print(clustered["lineage_length"].value_counts().sort_index().to_markdown())
    print("What were the lengths pre-clustering")
    print(clustered["lineage_collapsed"].str.len().value_counts().sort_index().to_markdown())
    print("What are the lengths post-clustering?")
    print(clustered["centroid"].str.len().value_counts().sort_index().to_markdown())


def main():


    collapsed = pd.read_csv(DATADIR / "combined-collapsed-counts-len17.tsv", sep="\t")
    centroids = pd.read_csv(
        DATADIR / "cluster" / "clustered-lineages.r3d3.tsv",
        sep="\t",
        names=["centroid", "counts", "obs"],
        usecols=[0, 2],
    )
    centroids["obs"] = centroids["obs"].str.split(",")
    centroids = centroids.explode("obs")
    clustered = collapsed.merge(
        centroids, how="left", left_on="lineage_collapsed", right_on="obs"
    ).drop(columns="obs")

    show_lengths(clustered)

    unique_lineages = (
        clustered.groupby(["umi", "cell", "sample"])
        .agg(unique_lineages=("centroid", "nunique"))
        .reset_index()
    )

    # drop non-unique umi-cell-sample's i.e. with multiple lineages
    unique_cell_umi = clustered.merge(
        unique_lineages, how="inner", on=["umi", "cell", "sample"]
    ).query("unique_lineages==1")

    lin_per_cell = (
        unique_cell_umi.groupby(["cell", "sample"])
        .agg(n_lineages=("centroid", "nunique"))
        .groupby("sample")
        .value_counts()
        .reset_index(name="count")
    )

    alt.Chart(lin_per_cell, title="Lineages per cell").mark_bar().encode(
        x="sample",
        y=alt.Y("sum(count)", stack="normalize", title="proportion of total cells"),
        color=alt.Color("n_lineages:O", sort="-color"),
    ).properties(width=300, height=200, title="Lineages per cell").save(
        str(OUTSDIR / "lin_per_cell.svg")
    )

    umi_per_cell = (
        unique_cell_umi.groupby(["sample", "cell", "centroid"])
        .agg(n_umis=("umi", "count"))
        .groupby("sample")
        .value_counts()
        .reset_index(name="count")
    )

    alt.Chart(umi_per_cell).mark_bar().encode(
        x=alt.X("count"),
        y=alt.Y("n_umis", bin=alt.Bin(maxbins=10)),
        facet=alt.Facet("sample", columns=2),
    ).properties(width=100, height=100).save(str(OUTSDIR / "n_umis_per_cell.svg"))

    df = (
        unique_cell_umi.groupby(["sample", "cell", "centroid"])
        .agg(n_umis=("umi", "count"))
        .reset_index()
        .rename(columns={"centroid": "lineage"})
    )

    df.to_csv(DATADIR / 'combinded-clustered-n_umi-counts.csv',index=False)

if __name__ == "__main__":
    main()
