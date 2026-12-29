"""Write diagnostics before the aggregate validation target checks for failures."""
import json
from pathlib import Path
import sys

inputs = snakemake.input
params = snakemake.params
sys.path.insert(0, str(Path(inputs.validator).parents[1]))
from api.validate_associations import validate_modality

results = validate_modality(
    inputs.indexes, inputs.covariates, inputs.cohorts, inputs.panel[0], inputs.top,
    params.release, params.tissues, snakemake.wildcards.modality, params.mapping,
    params.settings["pairs_per_dataset"], params.settings["log10_tolerance"],
)
report = dict(release=params.release, mapping=params.mapping, settings=params.settings, results=results)
Path(snakemake.output[0]).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
