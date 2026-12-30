"""Verify prediction matrices against the model inventory before publishing."""
from itertools import product
import json
from pathlib import Path
from zipfile import ZipFile

import pandas as pd


def read(path):
    return pd.read_table(path, dtype=str, keep_default_na=False)


def prepare(inputs, outputs, params):
    genes = read(inputs.genes)["gene_id"]
    stats = read(inputs.stats)
    keys = ["tissue", "modality", "phenotype_id"]
    if stats.duplicated(keys).any() or genes.duplicated().any():
        raise ValueError("Duplicate model or gene")
    pairs = list(product(params.tissues, params.modalities))
    if set(zip(stats.tissue, stats.modality)) - set(pairs):
        raise ValueError("Model inventory includes unconfigured datasets")
    rfids = None
    for (tissue, modality), archive, inventory in zip(
            pairs, inputs.archives, inputs.inventories, strict=True):
        with ZipFile(archive) as z:
            panel = set(z.read("rfids.tsv").rstrip(b"\n").split(b"\t"))
        if rfids is None:
            rfids = panel
        if rfids != panel:
            raise ValueError(f"RFID panel differs in {archive}")
        subset = stats[(stats.tissue == tissue) & (stats.modality == modality)]
        if set(Path(inventory).read_text().splitlines()) != set(subset.phenotype_id):
            raise ValueError(f"Matrix and model IDs differ in {archive}")
        expected = subset.phenotype_id.str.split("__", n=1).str[0]
        expected = expected.str.removeprefix(modality + "~")
        if not expected.equals(subset.gene_id):
            raise ValueError(f"Gene assignments disagree in {archive}")

    unique = stats.drop_duplicates(["modality", "phenotype_id"])
    counts = unique.groupby("gene_id").size()
    if not counts.index.isin(genes).all():
        raise ValueError("Prediction genes absent from release annotation")
    table = genes.to_frame()
    table["n_heritable_phenotypes"] = genes.map(counts).fillna(0).astype(int)
    table.to_csv(outputs.counts, sep="\t", index=False)
    stats.to_csv(outputs.stats, sep="\t", index=False)
    panel = dict(models=params.models, cohort=params.cohort,
                 round=params.cohort.removeprefix("round").replace("_", "."),
                 rat_count=len(rfids), gene_count=len(counts), phenotype_count=len(unique))
    Path(outputs.panel).write_text(json.dumps(panel, indent=2) + "\n")


if __name__ == "__main__":
    prepare(snakemake.input, snakemake.output, snakemake.params)
