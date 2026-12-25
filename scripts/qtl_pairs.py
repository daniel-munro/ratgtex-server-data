"""Stream the large pair tables, keeping upstream numeric strings intact."""

import csv
import gzip


def rows(path):
    with gzip.open(path, "rt") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def export(source, destination, cis):
    with gzip.open(source, "rt") as src, gzip.open(destination, "wt", compresslevel=3) as dst:
        header = next(src).rstrip("\n").split("\t")
        rename = {"pval": "pval_nominal", "b": "slope", "b_se": "slope_se"}
        pid = header.index("phenotype_id")
        variant = header.index("variant_id")
        fields = ["tissue", "modality", "gene_id"] + [rename.get(k, k) for k in header]
        if cis:
            fields.append("tss_distance")
        dst.write("\t".join(fields) + "\n")
        for line in src:
            values = line.rstrip("\n").split("\t")
            gene = gene_ids[values[pid]]
            if cis:
                chrom, position = values[variant].split(":")
                gene_chrom, tss, sign = genes[gene]
                if chrom != gene_chrom:
                    raise ValueError(f"Unexpected cis chromosome for {gene}: {chrom}")
                values.append(str(sign * (int(position) - tss)))
            dst.write("\t".join([tissue, modality, gene, *values]) + "\n")


tissue = snakemake.wildcards.tissue
modality = snakemake.wildcards.modality
if snakemake.params.cis:
    genes = {
        r["gene_id"]: (r["chromosome"], int(r["tss"]), 1 if r["strand"] == "+" else -1)
        for r in rows(snakemake.input.genes)
    }
gene_ids = {
    r["phenotype_id"]: r["gene_id"] for r in rows(snakemake.input.annotations)
    if r["normalized"] == "1"
}
export(snakemake.input.pairs, snakemake.output[0], snakemake.params.cis)
