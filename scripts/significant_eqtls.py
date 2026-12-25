"""Group significant cis-expression pairs by gene without holding the release in RAM."""

import csv
import gzip
from itertools import groupby
import os
import subprocess
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile


def records(paths):
    for path in paths:
        with gzip.open(path, "rt") as stream:
            header = next(stream).rstrip("\n").split("\t")
            indices = [header.index(k) for k in ("gene_id", "tissue", "variant_id",
                                                 "pval_nominal", "slope")]
            for line in stream:
                row = line.rstrip("\n").split("\t")
                yield [row[i] for i in indices]


# Stable sort preserves tissue and within-tissue source order for pagination.
tmp = snakemake.resources.tmpdir
with tempfile.TemporaryFile(dir=tmp) as sorted_rows:
    with subprocess.Popen(
        ["sort", "-s", "-t", "\t", "-k1,1", "-S", "4G", "-T", tmp],
        env={**os.environ, "LC_ALL": "C"}, stdin=subprocess.PIPE,
        stdout=sorted_rows, text=True,
    ) as sort:
        writer = csv.writer(sort.stdin, delimiter="\t", lineterminator="\n")
        writer.writerows(records(snakemake.input.signif))
    if sort.returncode:
        raise subprocess.CalledProcessError(sort.returncode, sort.args)
    sorted_rows.seek(0)
    with ZipFile(snakemake.output.archive, "w", ZIP_DEFLATED) as archive:
        for gene, lines in groupby(sorted_rows, key=lambda line: line.split(b"\t", 1)[0]):
            with archive.open(gene.decode() + ".tsv", "w") as member:
                member.write(b"gene_id\ttissue\tvariant_id\tpval_nominal\tslope\n")
                member.writelines(lines)
