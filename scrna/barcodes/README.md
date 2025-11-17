# scRNA Barcodes
Processes barcodes sequnced through single cell RNA seq and assigns them to correct cells

## Setup

Initialize the environment using `mamba`:

```bash
make bootstrap # or mamba env create -p ./env -f env.yml
mamba activate ./env
```
## Pipeline

Update the `./config.yml` with the requisite metadata, then run `snakemake all`


