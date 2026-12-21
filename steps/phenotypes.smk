localrules: copy_covar_files, copy_expr_log2, copy_expr_tpm, copy_phenos_unnorm, copy_phenos_norm

rule copy_covar_files:
    input:
        pheast + "/intermediate/covar/{modality}.covar.tsv"
    output:
        out + "/covar/covar.{tissue}.{modality}." + version + ".tsv"
    shell:
        "cp {input:q} {output:q}"


rule copy_expr_log2:
    input:
        extras + ".expr.log2.bed.gz"
    output:
        out + "/expr/expr.log2.{tissue}." + build + ".bed.gz"
    shell:
        "cp {input:q} {output:q}"


rule copy_phenos_unnorm:
    input:
        phenos + "/unnorm/{modality}.bed"
    output:
        out + "/phenos/phenos.{tissue}.{modality}.unnorm." + build + ".bed.gz"
    shell:
        "bgzip -c {input:q} > {output:q}"


rule copy_phenos_norm:
    input:
        phenos + "/{modality}.bed.gz"
    output:
        out + "/phenos/phenos.{tissue}.{modality}.norm." + build + ".bed.gz"
    shell:
        "cp {input:q} {output:q}"


rule copy_expr_tpm:
    input:
        expand(rules.copy_phenos_unnorm.output, modality="expression", allow_missing=True)
    output:
        tpm
    shell:
        "cp {input:q} {output:q}"


rule median_gene_expression:
    input:
        expr=expand(tpm, tissue=tissues),
        genes=genes,
    output:
        median=f"{out}/expr/medianGeneExpression.{version}.tsv.gz",
        top=f"{out}/expr/topExpressedGene.{version}.tsv",
    params:
        tissues=tissues,
        version=version,
    resources:
        mem_mb=16000,
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/medianGeneExpression.R"
