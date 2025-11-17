import sys
from pathlib import Path

import altair as alt
import pandas as pd

MIN_LENGTH = int(sys.argv[1])
DATADIR = Path.cwd() / "data"
OUTSDIR = Path.cwd() / "outs" / "collapse"
[_.mkdir(exist_ok=True, parents=True) for _ in [DATADIR, OUTSDIR]]
RAW_DATA = DATADIR / "combined-raw-counts.tsv"
CELL_ALLOWLIST = DATADIR / "cell-barcode-allowlist.tsv"


def get_raw_data(path_to_raw):
    print("reading in raw counts")
    raw = pd.read_csv(path_to_raw, sep="\t")
    raw["lineage_length"] = raw["lineage"].str.len()
    # first we will deduplicate the data to remove PCR bias
    return raw


def get_cellbarcodes(path_to_allowlist):
    print("reading in cellbarcode allowlist")
    return pd.read_csv(path_to_allowlist, sep="\t")


def collapse_lineages(lineage, ref_lineages, len_cutoff):
    if len(lineage) >= len_cutoff:
        return lineage

    elif ref_lineages is None:
        return "fail"

    for candidate in ref_lineages:
        if lineage in candidate:
            return candidate

    return "fail"


def plot_uncollapsed_counts(df):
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
    ).properties(width=200, height=100).configure_title(anchor="middle",).save(
        str(OUTSDIR / "uncollapsed_counts_by_len.svg")
    )


def main():
    raw = get_raw_data(RAW_DATA)
    cell_allowlist = get_cellbarcodes(CELL_ALLOWLIST)
    print(f"Total starting reads: {raw.shape[0]}")

    # dedpulicate data prior to collapsing
    df = raw.drop_duplicates(subset=["sample", "cell", "umi", "lineage"]).drop(
        columns="read_info"
    )
    duplicated = raw.shape[0]
    deduplicated = df.shape[0]
    print(f"Removed {duplicated - deduplicated} duplicated reads.")
    cells = df.groupby(["sample"]).agg(n_cells=("cell", "nunique")).sum()["n_cells"]

    df = cell_allowlist.merge(df, how="inner", on=["cell", "sample"])

    filtered_cells = (
        df.groupby(["sample"]).agg(n_cells=("cell", "nunique")).sum()["n_cells"]
    )

    print(f"Removed {cells - filtered_cells} total cells.")
    print(f"Total pre-collapse reads: {df.shape[0]}")
    print(f"Total cells: {filtered_cells}")

    df.to_csv(DATADIR / "combined-filtered-counts.tsv", sep="\t", index=False)

    # make collapse reference map
    cell_ref_lineage_map = (
        raw.query("lineage_length>=@MIN_LENGTH")
        .groupby(["sample", "cell"])
        .agg({"lineage": "unique"})
        .to_dict()["lineage"]
    )

    print(f"collapsing lineages to minimum length {MIN_LENGTH}")
    df["lineage_collapsed"] = df.apply(
        lambda row: collapse_lineages(
            row["lineage"],
            cell_ref_lineage_map.get((row["sample"], row["cell"]), None),
            MIN_LENGTH,
        ),
        axis=1,
    )

    print("saving final results")
    df.query('lineage_collapsed!="fail"').to_csv(
        DATADIR / f"combined-collapsed-counts-len{MIN_LENGTH}.tsv",
        sep="\t",
        index=False,
    )

    (DATADIR / "cluster").mkdir(exist_ok=True)

    # output a text file of all "collapsed lineages"
    df.query('lineage_collapsed!="fail"')["lineage_collapsed"].sort_values().to_csv(
        DATADIR / "cluster" / "collapsed-lineages.txt", index=False, header=False
    )
    print("plotting uncollapsed length per sample")
    plot_uncollapsed_counts(df)

    print("DONE.")


if __name__ == "__main__":
    main()
