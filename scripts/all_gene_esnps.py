"""Assemble significant expression cis associations in a ZIP of per-gene files."""

from pathlib import Path
import zipfile

import pandas as pd

sig = []
for tissue, path in zip(snakemake.params.tissues, snakemake.input.signif, strict=True):
    d = pd.read_csv(
        path, sep="\t", usecols=["phenotype_id", "variant_id", "pval_nominal", "slope"]
    )
    d["phenotype_id"] = d["phenotype_id"].str.removeprefix("expression~")
    d = d.rename(
        columns={
            "variant_id": "variantId",
            "pval_nominal": "pValue",
            "slope": "nes",
        }
    )
    d[["chromosome", "pos"]] = d["variantId"].str.split(":", expand=True)
    d["tissueSiteDetailId"] = tissue
    sig.append(d)

sig = pd.concat(sig)

outfile = Path(snakemake.output.archive)
with zipfile.ZipFile(outfile, 'w', zipfile.ZIP_DEFLATED) as out:
    for gene, d in sig.groupby("phenotype_id"):
        d = d.drop(columns=["phenotype_id"])
        d_str = d.to_csv(
            sep="\t",
            index=False,
            float_format="%g",
        )
        out.writestr(f"{outfile.stem}/{gene}.txt", d_str)
