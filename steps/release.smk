# Describe each product once for both the workflow targets and the manifest.
from itertools import product

products = []


def register(kind, pattern, **dimensions):
    for values in product(*dimensions.values()):
        fields = dict(zip(dimensions, values))
        products.append(dict(kind=kind, path=str(pattern).format(**fields), **fields))


register("genes", genes)
register("exons", rules.exon_table.output.exon)
register("tissues", rules.tissue_info.output[0])
register("rats", rules.sample_table.output.rats_tsv)
register("samples", rules.sample_table.output.samples_tsv)
register("rat_ids", rules.copy_rat_ids.output[0], tissue=tissues)
register("genotypes", rules.copy_geno_files.output[0])
register("genotype_index", rules.copy_geno_files.output[1])
register("covariates", rules.copy_covar_files.output[0], tissue=tissues, modality=analyses)
register("log2_counts", rules.copy_expr_log2.output[0], tissue=tissues, modality=["expression"])
register("median_tpm", rules.median_gene_expression.output.median)
register("normalized", rules.copy_phenos_norm.output[0], tissue=tissues, modality=modalities)
register("unnormalized", rules.copy_phenos_unnorm.output[0], tissue=tissues, modality=modalities)
register("annotations", rules.phenotype_annotations.output[0], tissue=tissues, modality=modalities)
register("cis_top", rules.cis_summary.output.top, modality=analyses)
register("cis_independent", rules.cis_summary.output.independent, modality=analyses)
register("cis_significant", rules.cis_significant.output[0], tissue=tissues, modality=modalities)
register("trans", rules.trans.output[0], tissue=tissues, modality=modalities)
if config["mash_leads"]:
    register("mash_leads", mash, modality=["expression"])
register("gene_status", rules.gene_status.output[0])
register("top_expressed_genes", rules.median_gene_expression.output.top)
register("significant_eqtls", rules.significant_eqtls.output.archive)
register("autocomplete", rules.gene_info.output.autocomplete)
register("catalog", rules.api_catalog.output[0])
register("phenotype_index", normalized_index, tissue=tissues, modality=modalities, scale=["normalized"])
register("phenotype_index", tpm_index, tissue=tissues, modality=["expression"], scale=["tpm"])


def files_in(directory):
    return [p["path"] for p in products if p["path"].startswith(f"{out}/{directory}/")]


localrules: downloads, site, api

rule downloads:
    input:
        files_in("downloads")


rule site:
    input:
        files_in("site")


rule api:
    input:
        files_in("api")


rule manifest:
    input:
        files=[p["path"] for p in products],
        builder=builder,
    output:
        f"{out}/manifest.json"
    params:
        products=products,
        pipeline_dir=str(root),
        version=version,
        annotation=annotation.name,
        panel=panel,
        tissues={t: pipeline["tissues"][t] for t in tissues},
        modalities=pipeline["modalities"],
        analyses=analyses,
        assembly=config["assembly"],
        mapping=config["mapping"],
    script:
        "../scripts/manifest.py"
