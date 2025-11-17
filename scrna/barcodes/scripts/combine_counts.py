from pathlib import Path

import pandas as pd


def read_data(path_to_file):
    df = pd.read_csv(
        path_to_file, sep="\t", names=["read_info", "umi", "cell", "lineage"]
    )
    df["sample"] = path_to_file.name.split("_")[0]
    return df


if __name__ == "__main__":
    df = pd.concat(
        [
            read_data(path_to_file)
            for path_to_file in (Path.cwd() / "data/outs-pycashier").iterdir()
        ]
    )
    df.to_csv("data/combined-raw-counts.tsv", sep="\t", index=False)
