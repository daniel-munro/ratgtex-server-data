localrules: exon_table, sample_table, copy_rat_ids

rule tissue_info:
    input:
        info=root / "config/tissue_info.tsv",
        expr=expand(phenos + "/expression.bed.gz", tissue=tissues),
        eqtl=top_eqtl,
    output:
        f"{public}/metadata/tissues.{version}.tsv"
    params:
        tissues=tissues,
        fdr=config["mapping"]["cis_fdr"],
    resources:
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/tissue_info.R"


rule gene_info:
    input:
        gtf=annotation,
        twas_models=config["twas_models"],
        signif=expand(signif, tissue=tissues, modality="expression"),
    output:
        gene=genes,
        autocomplete=f"{out}/site/autocomplete.json",
    resources:
        mem_mb=16000,
        tmpdir=".snakemake/tmp",
    script:
        "../scripts/gene.R"


def phenotype_source(tissue, modality):
    suffix = "phenotype_groups.txt" if grouped[modality] else "bed.gz"
    return phenos.format(tissue=tissue) + f"/{modality}.{suffix}"


rule gene_status:
    input:
        genes=genes,
        phenos=[phenotype_source(t, m) for t in tissues for m in analyses],
        tested=expand(cis, tissue=tissues, modality=analyses),
        indep=expand(indep, tissue=tissues, modality=analyses),
    output:
        f"{out}/api/gene_status.tsv.gz"
    params:
        tissues=tissues,
        modalities=analyses,
    script:
        "../scripts/gene_status.py"


rule exon_table:
    input:
        gtf=release / "ref" / f"{annotation.stem}.genes.gtf"
    output:
        exon=f"{public}/metadata/exons.{build}.tsv.gz"
    script:
        "../scripts/exon.py"


rule sample_table:
    input:
        geno_log=root / pipeline["genotypes"]["metadata"],
        geo=[root / f"samples/geo/{acc}_series_matrix.txt.gz" for acc in config["geo"].values()],
        rat_ids=expand(release / "samples/rat_ids-{dataset}.txt", dataset=datasets),
    output:
        rats_tsv=f"{public}/metadata/rats.{version}.tsv",
        samples_tsv=f"{public}/metadata/samples.{version}.tsv",
    params:
        datasets=datasets,
        geo_datasets=list(config["geo"]),
    script:
        "../scripts/sample_table.R"


rule copy_rat_ids:
    input:
        release / "samples/rat_ids-{tissue}.txt"
    output:
        f"{public}/samples/rat_ids.{{tissue}}.{version}.txt"
    shell:
        "cp {input:q} {output:q}"
