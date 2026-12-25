"""Inventory only declared products, independent of old releases on disk."""

import csv
import hashlib
import json
from pathlib import Path
import subprocess


def revision(directory):
    def git(*args):
        return subprocess.check_output(["git", "-C", directory, *args], text=True).strip()

    return {"commit": git("rev-parse", "HEAD"), "dirty": bool(git("status", "--porcelain"))}


def inventory(products, root):
    for product in products:
        path = Path(product["path"])
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        yield {
            **product,
            "path": path.relative_to(root).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": digest.hexdigest(),
        }


params = snakemake.params
output = Path(snakemake.output[0])
tissue_table = next(p["path"] for p in params.products if p["kind"] == "tissues")
with open(tissue_table) as stream:
    tissues = {row["tissue"]: row for row in csv.DictReader(stream, delimiter="\t")}
for tissue, sources in params.tissues.items():
    row = tissues[tissue]
    if row["genotype_panel"] != params.panel:
        raise ValueError(f"Unexpected genotype panel for {tissue}")
    row["source_datasets"] = sources
    for field in ("sample_count", "expressed_gene_count", "egene_count"):
        row[field] = int(row[field])

manifest = {
    "schema_version": 1,
    "release": params.version,
    "assembly": params.assembly,
    "annotation": params.annotation,
    "genotype_panel": params.panel,
    "mapping": params.mapping,
    "tissues": [tissues[t] for t in params.tissues],
    "modalities": params.modalities,
    "analyses": params.analyses,
    "repositories_at_build": {
        "ratgtex-pipeline": revision(params.pipeline_dir),
        "ratgtex-server-data": revision(Path(snakemake.scriptdir).parent),
    },
    "files": list(inventory(params.products, output.parent)),
}
output.write_text(json.dumps(manifest, indent=2) + "\n")
