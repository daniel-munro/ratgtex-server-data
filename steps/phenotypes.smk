localrules: copy_covar_files, copy_expr_log2, copy_phenos_unnorm, copy_phenos_norm

rule copy_covar_files:
    input:
        pheast + "/intermediate/covar/{modality}.covar.tsv"
    output:
        f"{public}/covariates/{{modality}}.{{tissue}}.{version}.tsv"
    shell:
        "cp {input:q} {output:q}"


rule copy_expr_log2:
    input:
        extras + ".expr.log2.bed.gz"
    output:
        f"{public}/phenotypes/expression.{{tissue}}.log2_counts.{build}.bed.gz"
    shell:
        "cp {input:q} {output:q}"


rule copy_phenos_unnorm:
    input:
        phenos + "/unnorm/{modality}.bed"
    output:
        f"{public}/phenotypes/{{modality}}.{{tissue}}.unnormalized.{build}.bed.gz"
    shell:
        "bgzip -c {input:q} > {output:q}"


rule copy_phenos_norm:
    input:
        phenos + "/{modality}.bed.gz"
    output:
        f"{public}/phenotypes/{{modality}}.{{tissue}}.normalized.{build}.bed.gz"
    shell:
        "cp {input:q} {output:q}"


rule phenotype_annotations:
    input:
        normalized=rules.copy_phenos_norm.output[0],
        unnormalized=rules.copy_phenos_unnorm.output[0],
        groups=lambda w: phenotype_source(w.tissue, w.modality) if grouped[w.modality] else [],
    output:
        f"{public}/phenotypes/{{modality}}.{{tissue}}.annotations.{build}.tsv.gz"
    script:
        "../scripts/phenotype_annotations.py"


rule median_gene_expression:
    input:
        expr=expand(rules.copy_phenos_unnorm.output, tissue=tissues, modality="expression"),
        genes=genes,
    output:
        median=f"{public}/expression/median_tpm.{version}.tsv.gz",
        top=f"{out}/api/top_expressed_genes.tsv",
    params:
        tissues=tissues,
        version=version,
    resources:
        mem_mb=16000,
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/medianGeneExpression.R"
