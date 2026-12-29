"""Inventory only declared products, independent of old releases on disk."""

from contextlib import closing
import csv
import hashlib
import json
from pathlib import Path
import sqlite3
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

builder = Path(snakemake.input.builder)
builder_hash = hashlib.sha256(builder.read_bytes()).hexdigest()
files = list(inventory(params.products, output.parent))
hashes = {Path(item["path"]).name: item["sha256"] for item in files}
for item in files:
    if item["kind"] not in ("phenotype_index", "catalog"):
        continue
    path = output.parent / item["path"]
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        meta = {k: json.loads(v) for k, v in db.execute("SELECT key,value FROM metadata")}
    if meta["release"] != params.version or meta["builder_sha256"] != builder_hash:
        raise ValueError(f"Wrong release or builder for {path}")
    if item["kind"] == "phenotype_index":
        if any(item[key] != meta[key] for key in ("modality", "scale", "tissue")):
            raise ValueError(f"Wrong phenotype index: {path}")
    elif meta["analyses"] != params.analyses:
        raise ValueError(f"Wrong analysis list in {path}")
    for name, digest in meta["sources"].items():
        if hashes[name] != digest:
            raise ValueError(f"{path} is stale for {name}")
    item["format"] = meta["format"]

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
        "ratgtex-portal": revision(builder.parents[1]),
        "ratgtex-pipeline": revision(params.pipeline_dir),
        "ratgtex-server-data": revision(Path(snakemake.scriptdir).parent),
    },
    "builder_sha256": builder_hash,
    "files": files,
}
output.write_text(json.dumps(manifest, indent=2) + "\n")
