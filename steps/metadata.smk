localrules: exon_table, sample_table, copy_meta_files

rule tissue_info:
    input:
        info=root / "config/tissue_info.tsv",
        expr=expand(phenos + "/expression.bed.gz", tissue=tissues),
        eqtl=top_eqtl,
    output:
        f"{out}/tissue_info.{version}.tsv"
    params:
        tissues=tissues,
        version=version,
    script:
        "../scripts/tissue_info.R"


rule gene_info:
    input:
        gtf=annotation,
        twas_models=config["twas_models"],
        signif=expand(signif, tissue=tissues, modality="expression"),
    output:
        gene=genes,
        autocomplete=f"{out}/autocomplete.{version}.json",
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
        f"{out}/gene_status.{version}.tsv"
    params:
        tissues=tissues,
        modalities=analyses,
    script:
        "../scripts/gene_status.py"


rule exon_table:
    input:
        gtf=release / "ref" / f"{annotation.stem}.genes.gtf"
    output:
        exon=f"{out}/exon.{version}.tsv"
    script:
        "../scripts/exon.py"


rule sample_table:
    input:
        geno_log=root / pipeline["genotypes"]["metadata"],
        geo=[root / f"samples/geo/{acc}_series_matrix.txt.gz" for acc in config["geo"].values()],
        rat_ids=expand(release / "samples/rat_ids-{dataset}.txt", dataset=datasets),
    output:
        rats_tsv=f"{out}/ref/RatGTEx_rats.{version}.tsv",
        samples_tsv=f"{out}/ref/RatGTEx_samples.{version}.tsv",
        rats_html=f"{out}/ref/rats.{version}.html",
        samples_html=f"{out}/ref/samples.{version}.html",
    params:
        datasets=datasets,
        geo_datasets=list(config["geo"]),
    script:
        "../scripts/sample_table.R"


rule copy_meta_files:
    input:
        release / "samples/{ftype}-{tissue}.txt"
    output:
        out + "/{ftype}/{ftype}.{tissue}." + version + ".txt"
    wildcard_constraints:
        ftype="fastq_map|rat_ids"
    shell:
        "cp {input:q} {output:q}"
