"""Annotate the union of both BEDs, including phenotypes filtered at normalization."""

import csv
import gzip


def coordinates(path):
    loci = {}
    with gzip.open(path, "rt") as bed:
        if next(bed).split("\t", 4)[:4] != ["#chr", "start", "end", "phenotype_id"]:
            raise ValueError(f"Unexpected BED header in {path}")
        for line in bed:
            chrom, start, end, pid, _ = line.split("\t", 4)
            if pid in loci:
                raise ValueError(f"Duplicate phenotype {pid} in {path}")
            loci[pid] = (chrom, start, end)
    return loci


def annotate(inputs, output, tissue, modality):
    normalized = coordinates(inputs.normalized)
    raw = coordinates(inputs.unnormalized)
    groups = {}
    if inputs.groups:
        with open(inputs.groups) as stream:
            for pid, gene in csv.reader(stream, delimiter="\t"):
                if pid in groups:
                    raise ValueError(f"Duplicate phenotype in group mapping: {pid}")
                groups[pid] = gene
        if groups.keys() != normalized.keys():
            raise ValueError(f"Group mapping differs from {inputs.normalized}")

    with gzip.open(output, "wt") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["tissue", "modality", "gene_id", "phenotype_id", "chromosome",
                         "start", "end", "normalized", "unnormalized"])
        for pid, locus in (raw | normalized).items():
            prefix, suffix = pid.split("~", 1)
            # Raw-only phenotypes have no normalized group mapping.
            gene = suffix.partition("__")[0]
            if prefix != modality or not gene or groups.get(pid, gene) != gene:
                raise ValueError(f"Unexpected phenotype or group for {modality}: {pid}")
            if pid in raw and raw[pid] != locus:
                raise ValueError(f"BED coordinates disagree for {pid}")
            writer.writerow([tissue, modality, groups.get(pid, gene), pid, *locus,
                             int(pid in normalized), int(pid in raw)])


annotate(snakemake.input, snakemake.output[0], snakemake.wildcards.tissue,
         snakemake.wildcards.modality)
