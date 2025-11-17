from pathlib import Path

import pandas as pd
import yaml

DATADIR = Path(__file__).parent.parent / "data"
BARCODES_PATH = DATADIR / "cellranger" / "barcodes.tsv"
CELL_SAMPLE_PATH = DATADIR / "cell-barcode-allowlist.tsv"


def get_sample_map():
    with (Path(__file__).parent.parent / "config.yml").open("r") as f:
        config = yaml.load(f, Loader=yaml.Loader)
    return {info["index"]: sample for sample, info in config["samples"].items()}


def read_barcodes(barcodes_path):
    return pd.read_csv(barcodes_path, sep="\t", names=["barcode"])


def main():
    df = read_barcodes(BARCODES_PATH)

    df[["cell", "sample_index"]] = df["barcode"].str.split("-", expand=True)

    df["sample"] = df["sample_index"].astype(int).map(get_sample_map())

    df[["cell", "sample"]].to_csv(CELL_SAMPLE_PATH, sep="\t", index=False)


if __name__ == "__main__":
    main()
