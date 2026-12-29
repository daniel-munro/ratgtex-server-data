"""Supply the portal catalog builder with all configured independent analyses."""
from pathlib import Path
import sys

inputs = snakemake.input
sys.path.insert(0, str(Path(inputs.builder).parents[1]))
from api.prepare_release import build_catalog

build_catalog(
    snakemake.output[0], snakemake.params.release, inputs.genes, inputs.exons,
    inputs.tissues, inputs.status, inputs.top,
    dict(zip(snakemake.params.analyses, inputs.independent, strict=True)),
)
