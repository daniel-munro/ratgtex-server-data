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
public = f"{out}/downloads"
build = f"{version}_{config['assembly']['build']}"
genes = f"{public}/metadata/genes.{build}.tsv.gz"
top_eqtl = f"{public}/qtl/cis_top.expression.{build}.tsv.gz"
mash = f"{public}/mash/tissue_gene_leads.expression.{build}.tsv.gz"

wildcard_constraints:
    tissue="|".join(tissues),
    modality="|".join(analyses)

include: "steps/metadata.smk"
include: "steps/genotypes.smk"
include: "steps/phenotypes.smk"
include: "steps/qtl.smk"
include: "steps/api.smk"
include: "steps/predictions.smk"
include: "steps/release.smk"


rule all:
    default_target: True
    input:
        rules.manifest.output
