if config["mash_leads"]:
    rule copy_mash_tissue_gene_leads:
        input:
            config["mash_leads"]
        output:
            mash
        shell:
            "cp {input:q} {output:q}"


rule cis_summary:
    input:
        alleles=alleles,
        genes=genes,
        cis_indep=expand(indep, tissue=tissues, allow_missing=True),
        cis_qtl=expand(cis, tissue=tissues, allow_missing=True),
        afc=lambda w: expand(extras + ".aFC.tsv", tissue=tissues) if w.modality == "expression" else [],
    output:
        top=f"{public}/qtl/cis_top.{{modality}}.{build}.tsv.gz",
        independent=f"{public}/qtl/cis_independent.{{modality}}.{build}.tsv.gz",
    params:
        tissues=tissues,
        grouped=lambda w: grouped[w.modality],
    resources:
        mem_mb=32000,
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/cis_summary.R"


rule cis_significant:
    input:
        pairs=signif,
        genes=genes,
        annotations=rules.phenotype_annotations.output[0],
    output:
        f"{public}/qtl/cis_significant.{{modality}}.{{tissue}}.{build}.tsv.gz"
    params:
        cis=True,
    resources:
        runtime="12h",
    script:
        "../scripts/qtl_pairs.py"


rule trans:
    input:
        pairs=extras + ".{modality}.trans_qtl_pairs.txt.gz",
        annotations=rules.phenotype_annotations.output[0],
    output:
        f"{public}/qtl/trans.{{modality}}.{{tissue}}.{build}.tsv.gz"
    params:
        cis=False,
    script:
        "../scripts/qtl_pairs.py"


rule significant_eqtls:
    input:
        signif=expand(rules.cis_significant.output[0], tissue=tissues, modality="expression"),
    output:
        archive=f"{out}/api/significant_eqtls.zip"
    resources:
        mem_mb=12000,
        runtime="12h",
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/significant_eqtls.py"
