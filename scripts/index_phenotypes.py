"""Pass declared BED, annotation and threshold inputs to the portal builder."""
from pathlib import Path
import sys

inputs = snakemake.input
sys.path.insert(0, str(Path(inputs.builder).parents[1]))
from api.prepare_release import build_phenotypes

normalized = snakemake.params.scale == "normalized"
build_phenotypes(
    snakemake.output[0], snakemake.params.release, snakemake.wildcards.tissue,
    snakemake.wildcards.modality if normalized else "expression", snakemake.params.scale,
    inputs.bed, inputs.annotations, inputs.top if normalized else None,
)
