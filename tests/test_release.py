"""Exercise every release rule on a tiny synthetic dataset, without Slurm."""

from contextlib import closing
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import tempfile
import unittest
from zipfile import ZipFile

import pysam
import yaml


ROOT = Path(__file__).resolve().parents[1]
PVAL = "1.2345678901234567e-33"


def prepare(work):
    def write(name, text):
        path = work / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with (gzip.open(path, "wt") if name.endswith(".gz") else path.open("w")) as f:
            f.write(text)

    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    config.update(ratgtex=".", portal=str((ROOT / config["portal"]).resolve()), twas_models="models.tsv", geo={"Brain": "GSE1"})
    config.update(predict="predict", prediction_cohort="round11_3")
    prediction = "predict/data/predictions/v5/round11_3/"
    write(prediction + "phenotype_stats.tsv.gz",
          "tissue\tmodality\tgene_id\tphenotype_id\nBrain\texpression\tG\texpression~G\n"
          "Brain\tRNA_editing\tG\tRNA_editing~G__chr1_41\n")
    write("config.yaml", yaml.safe_dump(config))
    write("config/config.yaml", """version: v5
genotypes: {panel: panel, metadata: meta.csv}
ref_anno: ref/anno.gtf
tissues: {Brain: [Brain]}
modalities:
  expression: {grouped: false}
  RNA_editing: {grouped: true}
cross_modality: true
""")
    for kind in ["datasets", "tissues"]:
        write(f"config/{kind}.txt", "Brain\n")
    write("config/tissue_info.tsv",
          "tissue\ttissueSiteDetail\ttissueSite\tcolorHex\tcolorRgb\tdataset\n"
          "Brain\tBrain\tBrain\t000000\t0,0,0\tpanel\n")
    samples = "Rat1\tRat2\tRat3\tRat4"
    write("v5/samples/rat_ids-Brain.txt", samples.replace("\t", "\n") + "\n")
    write("meta.csv", "rfid,sex,coatcolor\nRat1,F,BLACK\nRat2,M,ALBINO\nRat3,F,BLACK\nRat4,M,ALBINO\n")
    write("samples/geo/GSE1_series_matrix.txt.gz",
          "!Sample_title\tRat1\tRat2\n!Sample_geo_accession\tGSM1\tGSM2\n"
          "!Sample_relation\tBioSample: SAM1\tBioSample: SAM2\n"
          "!Sample_relation\tSRA: SRX1\tSRA: SRX2\n")
    write("models.tsv", "ID\nG\n")
    gene = 'chr1\ttest\tgene\t10\t50\t.\t-\t.\tgene_id "G"; transcript_id "";\n'
    write("ref/anno.gtf", gene)
    write("v5/ref/anno.genes.gtf", gene + gene.replace("gene\t", "exon\t").rstrip()
          + ' exon_number "1"; exon_id "G_1";\n')
    write("v5/geno/panel.alleles.tsv.gz", "chr1:30\tA\tG\n")
    write("v5/geno/panel.vcf",
          '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n'
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
          f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n'
          'chr1\t30\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/0\t0/1\t1/1\n')
    pysam.tabix_index(str(work / "v5/geno/panel.vcf"), preset="vcf")

    extra = "v5/qtl_extra/Brain/Brain."
    write(extra + "aFC.tsv", "pid\tsid\tlog2_aFC\nexpression~G\tchr1:30\t0.987654321\n")
    phenos = "v5/pantry/phenotyping/Brain/output/"
    pheast = "v5/pantry/pheast/Brain/"
    for mode in ["expression", "RNA_editing", "cross_modality"]:
        pid = "expression~G" if mode == "expression" else "RNA_editing~G__chr1_41"
        if mode != "expression":
            write(phenos + mode + ".phenotype_groups.txt", f"{pid}\tG\n")
        write(pheast + f"intermediate/covar/{mode}.covar.tsv", f"ID\t{samples}\nPC1\t1\t-1\t1\t-1\n")
        header = ("phenotype_id\tnum_var\tvariant_id\tstart_distance\tend_distance\taf\t"
                  "pval_nominal\tslope\tslope_se\tpval_beta")
        row = f"{pid}\t1\tchr1:30\t-20\t-20\t0.5\t0.20483276469913353\t1\t0.1\t0.001"
        if mode != "expression":
            header += "\tgroup_id"
            row += "\tG"
        qtl = pheast + f"output/qtl/{mode}.cis"
        write(qtl + "_qtl.txt.gz", header + "\tqval\tpval_nominal_threshold\n" + row + "\t0.01\t0.001\n")
        write(qtl + "_independent_qtl.txt.gz", header + "\trank\n" + row + "\t1\n")
        if mode == "cross_modality":
            continue
        write(prediction + f"matrices/pred-round11_3-Brain-{mode}.tsv.gz",
              f"phenotype_id\t001\t002\n{pid}\t0.0020\t-0.7\n")
        bed = f"#chr\tstart\tend\tphenotype_id\t{samples}\nchr1\t49\t50\t{pid}\t1\t2\t3\t4\n"
        if mode == "expression":
            write(extra + "expr.log2.bed.gz", bed)
        write(phenos + mode + ".bed.gz", bed)
        write(phenos + "unnorm/" + mode + ".bed", bed + f"chr1\t59\t60\t{mode}~H\t0\t0\t0\t0\n")
        write(extra + mode + ".cis_qtl_signif.txt.gz",
              f"phenotype_id\tvariant_id\tstart_distance\tpval_nominal\tslope\n{pid}\tchr1:30\t-20\t{PVAL}\t1\n")
        write(extra + mode + ".trans_qtl_pairs.txt.gz",
              f"variant_id\tphenotype_id\tpval\tb\tb_se\taf\nchr2:1\t{pid}\t{PVAL}\t1\t0.1\t0.5\n")


class ReleaseTest(unittest.TestCase):
    def test_release(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
            work = Path(tmp)
            prepare(work)
            subprocess.run(["snakemake", "--snakefile", str(ROOT / "Snakefile"),
                            "--cores", "2", "--executor", "local", "all", "validate", "predictions"], cwd=work, check=True,
                           env={**os.environ, "XDG_CACHE_HOME": str(work / "cache")})
            panel = work / "data/predictions/v5/round11_3"
            info = json.loads((panel / "predictions.json").read_text())
            self.assertEqual((info["rat_count"], info["phenotype_count"], info["gene_count"]), (2, 2, 1))
            self.assertEqual({path.name for path in (panel / "downloads").iterdir()}, {
                "pred-round11_3-Brain-expression.v5.tsv.gz",
                "pred-round11_3-Brain-RNA_editing.v5.tsv.gz",
                "phenotype_stats.round11_3.v5.tsv.gz",
                "gene_heritable_phenotype_counts.round11_3.v5.tsv",
            })
            with ZipFile(panel / "api/pred-round11_3-Brain-RNA_editing.v5.zip") as z:
                self.assertEqual(z.read("genes/G.tsv"), b"RNA_editing~G__chr1_41\t0.0020\t-0.7\n")
            release = work / "data/v5"
            manifest = json.loads((release / "manifest.json").read_text())
            files = {}
            for item in manifest["files"]:
                path = release / item["path"]
                self.assertNotIn("fastq", item["path"])
                self.assertEqual(item["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
                files[item["kind"], item.get("modality")] = path

            indexes = [x for x in manifest["files"] if x["kind"] == "phenotype_index"]
            self.assertEqual(len(indexes), 3)
            for item in indexes:
                with closing(sqlite3.connect(release / item["path"])) as db:
                    genes = db.execute("SELECT gene_id FROM phenotype ORDER BY gene_id").fetchall()
                    self.assertEqual(genes, [("G",), ("H",)] if item["scale"] == "tpm" else [("G",)])
                    self.assertEqual(db.execute("SELECT value FROM threshold").fetchall(),
                                     [] if item["scale"] == "tpm" else [(0.001,)])
            with closing(sqlite3.connect(files["catalog", None])) as db:
                self.assertEqual(db.execute("SELECT count(*) FROM association").fetchone(), (3,))
                self.assertEqual(db.execute("SELECT modality FROM association WHERE analysis='cross_modality'").fetchone(),
                                 ("RNA_editing",))
                self.assertEqual(db.execute("SELECT RNA_editing FROM gene_status").fetchone(), (3,))
                self.assertEqual(db.execute("SELECT log2_afc FROM association WHERE analysis='expression'").fetchone(),
                                 (0.987654321,))
            for mode in ("expression", "RNA_editing"):
                report = json.loads((work / f"reports/v5/nominal.{mode}.json").read_text())
                self.assertEqual(report["results"][0]["tested"], 1)
                self.assertEqual(report["results"][0]["failures"], [])

            def rows(kind, mode):
                with gzip.open(files[kind, mode], "rt") as stream:
                    return list(csv.DictReader(stream, delimiter="\t"))

            self.assertEqual(rows("cis_top", "expression")[0]["log2_afc"], "0.987654321")
            self.assertEqual(rows("cis_independent", "cross_modality")[0]["modality"], "RNA_editing")
            self.assertEqual(rows("annotations", "RNA_editing")[1]["normalized"], "0")
            for mode in ["RNA_editing", "expression"]:
                self.assertEqual(rows("trans", mode)[0]["pval_nominal"], PVAL)
                pair = rows("cis_significant", mode)[0]
                self.assertEqual((pair["start_distance"], pair["tss_distance"]), ("-20", "20"))
            with ZipFile(files["significant_eqtls", None]) as archive:
                self.assertIn(PVAL.encode(), archive.read("G.tsv"))


if __name__ == "__main__":
    unittest.main()
