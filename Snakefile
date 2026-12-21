from pathlib import Path

import yaml

configfile: "config.yaml"

root = Path(config["ratgtex"])
pipeline = yaml.safe_load((root / "config/config.yaml").read_text())
version = pipeline["version"]
release = root / version
datasets = (root / "config/datasets.txt").read_text().splitlines()
tissues = (root / "config/tissues.txt").read_text().splitlines()
modalities = list(pipeline["modalities"])
grouped = {m: spec["grouped"] for m, spec in pipeline["modalities"].items()}
if pipeline["cross_modality"]:
    grouped["cross_modality"] = True
analyses = list(grouped)

panel = pipeline["genotypes"]["panel"]
annotation = root / pipeline["ref_anno"]
phenos = str(release / "pantry/phenotyping/{tissue}/output")
pheast = str(release / "pantry/pheast/{tissue}")
cis = pheast + "/output/qtl/{modality}.cis_qtl.txt.gz"
indep = pheast + "/output/qtl/{modality}.cis_independent_qtl.txt.gz"
extras = str(release / "qtl_extra/{tissue}/{tissue}")
signif = extras + ".{modality}.cis_qtl_signif.txt.gz"
alleles = release / f"geno/{panel}.alleles.tsv.gz"

out = f"data/{version}"
build = f"{version}_rn8"
genes = f"{out}/gene.{version}.tsv"
top_eqtl = f"{out}/eqtl/top_assoc.{build}.tsv"
tpm = out + "/expr/expr.tpm.{tissue}." + build + ".bed.gz"
mash = f"{out}/mash/mash_tissue_gene_leads.expression.{build}.tsv.gz"


include: "steps/metadata.smk"
include: "steps/genotypes.smk"
include: "steps/phenotypes.smk"
include: "steps/qtl.smk"


rule all:
    default_target: True
    input:
        rules.tissue_info.output,
        rules.gene_info.output,
        rules.gene_status.output,
        rules.exon_table.output,
        rules.sample_table.output,
        expand(rules.copy_meta_files.output, tissue=tissues, ftype=["fastq_map", "rat_ids"]),
        rules.copy_geno_files.output,
        expand(rules.copy_covar_files.output, tissue=tissues, modality=analyses),
        expand(rules.copy_expr_log2.output, tissue=tissues),
        expand(tpm, tissue=tissues),
        rules.median_gene_expression.output,
        expand(rules.copy_phenos_norm.output, tissue=tissues, modality=modalities),
        expand(rules.copy_phenos_unnorm.output, tissue=tissues, modality=modalities),
        rules.eqtl_combined_files.output,
        rules.all_gene_esnps.output,
        expand(rules.xqtl_combined_files.output, modality=analyses),
        expand(rules.xqtl_signif_files.output, tissue=tissues, modality=modalities),
        expand(rules.xqtl_trans_files.output, tissue=tissues, modality="expression"),
        [mash] if config["mash_leads"] else [],
