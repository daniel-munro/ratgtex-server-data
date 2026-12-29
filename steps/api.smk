portal = Path(config["portal"]).resolve()
builder = portal / "api/prepare_release.py"
validator = portal / "api/validate_associations.py"
association = portal / "api/association.py"
index_dir = out + "/api/phenotypes/{tissue}"
normalized_index = index_dir + "/{modality}.normalized.sqlite3"
tpm_index = index_dir + "/expression.tpm.sqlite3"


rule api_normalized:
    input:
        builder=builder,
        bed=rules.copy_phenos_norm.output[0],
        annotations=rules.phenotype_annotations.output[0],
        top=rules.cis_summary.output.top,
    output:
        normalized_index
    wildcard_constraints:
        modality="|".join(modalities)
    params:
        release=version,
        scale="normalized",
    resources:
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/index_phenotypes.py"


rule api_tpm:
    input:
        builder=builder,
        bed=str(rules.copy_phenos_unnorm.output[0]).replace("{modality}", "expression"),
        annotations=str(rules.phenotype_annotations.output[0]).replace("{modality}", "expression"),
    output:
        tpm_index
    params:
        release=version,
        scale="tpm",
    resources:
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/index_phenotypes.py"


rule api_catalog:
    input:
        builder=builder,
        genes=genes,
        exons=rules.exon_table.output.exon,
        tissues=rules.tissue_info.output[0],
        status=rules.gene_status.output[0],
        top=rules.median_gene_expression.output.top,
        independent=expand(rules.cis_summary.output.independent, modality=analyses),
    output:
        f"{out}/api/catalog.sqlite3"
    params:
        release=version,
        analyses=analyses,
    resources:
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/index_catalog.py"


rule validate_modality:
    input:
        builder=builder,
        validator=validator,
        association=association,
        indexes=expand(normalized_index, tissue=tissues, allow_missing=True),
        covariates=expand(rules.copy_covar_files.output, tissue=tissues, allow_missing=True),
        cohorts=expand(rules.copy_rat_ids.output, tissue=tissues),
        panel=rules.copy_geno_files.output,
        top=rules.cis_summary.output.top,
    output:
        f"reports/{version}/nominal.{{modality}}.json"
    wildcard_constraints:
        modality="|".join(modalities)
    params:
        release=version,
        tissues=tissues,
        mapping=config["mapping"],
        settings=config["validation"],
    resources:
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/validate_modality.py"


localrules: validate

rule validate:
    input:
        expand(rules.validate_modality.output, modality=modalities)
    run:
        import json
        reports = [json.loads(Path(path).read_text()) for path in input]
        results = [row for report in reports for row in report["results"]]
        failures = sum(len(r["failures"]) for r in results)
        tested = sum(r["tested"] for r in results)
        print(f"{tested} nominal tests, {failures} failures across {len(results)} datasets")
        if failures:
            raise ValueError(f"Nominal validation failed. See reports/{version}/nominal.*.json")
