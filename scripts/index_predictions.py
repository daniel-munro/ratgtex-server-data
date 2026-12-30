"""Use the portal's index format and record matrix row IDs for release checks."""
import sys

sys.path.insert(0, snakemake.params.portal)
from api.prepare_predictions import build_index

build_index(snakemake.input.matrix, snakemake.output.archive,
            modality=snakemake.wildcards.pred_modality,
            inventory=snakemake.output.inventory)
