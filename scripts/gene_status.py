"""Build one gene-page status row per annotated gene and merged tissue."""

import csv
import gzip
from itertools import product

import pandas as pd


def qtl_genes(path, key):
    with gzip.open(path, "rt") as handle:
        rows = csv.reader(handle, delimiter="\t")
        index = next(rows).index(key)
        return {row[index] for row in rows}


def gene_status(modality, phenos, tested_path, indep_path):
    if phenos.endswith(".bed.gz"):
        # Expression and stability have one phenotype per gene.
        key = "phenotype_id"
        with gzip.open(phenos, "rt") as handle:
            next(handle)
            available = {line.split("\t", 4)[3] for line in handle}
    else:
        key = "group_id"
        with open(phenos) as handle:
            available = {gene for _, gene in csv.reader(handle, delimiter="\t")}

    tested = qtl_genes(tested_path, key)
    significant = qtl_genes(indep_path, key)
    if not significant <= tested or not tested <= available:
        raise ValueError(f"Inconsistent phenotype and QTL gene sets for {phenos}")

    if key == "phenotype_id":
        prefix = modality + "~"
        if not all(pid.startswith(prefix) for pid in available):
            raise ValueError(f"Unexpected phenotype IDs in {phenos}")
        available = {pid.removeprefix(prefix) for pid in available}
        tested = {pid.removeprefix(prefix) for pid in tested}
        significant = {pid.removeprefix(prefix) for pid in significant}

    status = dict.fromkeys(available, "available")
    status.update(dict.fromkeys(tested, "tested"))
    status.update(dict.fromkeys(significant, "significant"))
    return status


def main(snakemake):
    inputs = snakemake.input
    tissues = snakemake.params.tissues
    modalities = snakemake.params.modalities
    genes = pd.read_csv(inputs.genes, sep="\t", usecols=["gene_id"], keep_default_na=False)
    frames = {t: genes.assign(tissue=t) for t in tissues}
    for (tissue, modality), phenos, tested, indep in zip(
        product(tissues, modalities), inputs.phenos, inputs.tested, inputs.indep, strict=True
    ):
        status = gene_status(modality, phenos, tested, indep)
        frames[tissue][modality] = genes.gene_id.map(status).fillna("unavailable")

    pd.concat(frames.values()).sort_values("gene_id", kind="stable").to_csv(
        snakemake.output[0], sep="\t", index=False
    )


main(snakemake)
