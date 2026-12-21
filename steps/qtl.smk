if config["mash_leads"]:
    rule copy_mash_tissue_gene_leads:
        input:
            config["mash_leads"]
        output:
            mash
        shell:
            "cp {input:q} {output:q}"


rule eqtl_combined_files:
    input:
        alleles=alleles,
        genes=genes,
        afc=expand(extras + ".aFC.tsv", tissue=tissues),
        cis_indep=expand(indep, tissue=tissues, modality="expression"),
        cis_qtl=expand(cis, tissue=tissues, modality="expression"),
    output:
        top_assoc=top_eqtl,
        eqtls_indep=f"{out}/eqtl/eqtls_indep.{build}.tsv",
    params:
        tissues=tissues,
    resources:
        mem_mb=32000,
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/eqtl_combined_files.R"


rule xqtl_combined_files:
    input:
        alleles=alleles,
        genes=genes,
        cis_indep=expand(indep, tissue=tissues, allow_missing=True),
        cis_qtl=expand(cis, tissue=tissues, allow_missing=True),
    output:
        top_assoc=out + "/xqtl/top_assoc.{modality}." + build + ".tsv",
        xqtls_indep=out + "/xqtl/xqtls_indep.{modality}." + build + ".tsv",
    params:
        tissues=tissues,
        grouped=lambda w: grouped[w.modality],
    resources:
        mem_mb=32000,
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/xqtl_combined_files.R"


rule xqtl_signif_files:
    input:
        signif=signif,
        genes=genes,
    output:
        signif=out + "/xqtl/cis_qtl_signif.{tissue}.{modality}." + build + ".txt.gz",
    resources:
        mem_mb=64000,
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/cis_qtl_signif.R"


rule xqtl_trans_files:
    input:
        extras + ".{modality}.trans_qtl_pairs.txt.gz"
    output:
        out + "/xqtl/trans_qtl_pairs.{tissue}.{modality}." + build + ".txt.gz"
    shell:
        r"""
        zcat {input:q} | sed '1s/\bb\b/slope/g; 1s/\bb_se\b/slope_se/g' | gzip -c > {output:q}
        """


rule all_gene_esnps:
    input:
        signif=expand(signif, tissue=tissues, modality="expression"),
    output:
        archive=f"{out}/eqtl/all_gene_esnps.{version}.zip"
    params:
        tissues=tissues,
    resources:
        mem_mb=128000,
        tmpdir=".snakemake/tmp",
    retries: 2
    script:
        "../scripts/all_gene_esnps.py"
