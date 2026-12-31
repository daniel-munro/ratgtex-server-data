"""Package predictions from the current release for the selected genotype round."""

pred_round = config["prediction_cohort"]
pred_base = f"data/predictions/{version}/{pred_round}"
pred_source = Path(config["predict"]) / pred_base
pred_matrices = pred_source / "matrices"

pred_name = "pred-" + pred_round + "-{pred_tissue}-{pred_modality}"
pred_public_name = f"{pred_name}.{version}"
pred_download = pred_base + "/downloads/" + pred_public_name + ".tsv.gz"
pred_zip = pred_base + "/api/" + pred_public_name + ".zip"
pred_inventory = pred_base + "/work/" + pred_name + ".tsv"
pred_dims = dict(pred_tissue=tissues, pred_modality=modalities)

rule prediction_download:
    input: str(pred_matrices / (pred_name + ".tsv.gz"))
    output: pred_download
    shell: "cp --reflink=auto {input:q} {output:q}"

rule prediction_index:
    input:
        matrix=pred_download,
        builder=portal / "api/prepare_predictions.py",
        reader=portal / "api/predictions.py"
    output:
        archive=pred_zip,
        inventory=pred_inventory
    params: portal=str(portal)
    resources: tmpdir=".snakemake/tmp", runtime="4h", mem_mb=4000
    script: "../scripts/index_predictions.py"

rule prediction_metadata:
    input:
        stats=str(pred_source / "phenotype_stats.tsv.gz"),
        genes=genes,
        inventories=expand(pred_inventory, **pred_dims),
        archives=expand(pred_zip, **pred_dims)
    output:
        panel=pred_base + "/predictions.json",
        counts=f"{pred_base}/downloads/gene_heritable_phenotype_counts.{pred_round}.{version}.tsv",
        stats=f"{pred_base}/downloads/phenotype_stats.{pred_round}.{version}.tsv.gz"
    params:
        models=version, cohort=pred_round,
        tissues=tissues, modalities=modalities
    resources: mem_mb=6000
    script: "../scripts/prediction_metadata.py"

rule predictions:
    input:
        rules.prediction_metadata.output,
        expand(pred_download, **pred_dims),
        expand(pred_zip, **pred_dims)
