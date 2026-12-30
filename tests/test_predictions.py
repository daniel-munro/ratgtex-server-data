"""Exercise the sibling portal builder and reader on tiny prediction matrices."""
import gzip
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace as NS
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT.parent / "ratgtex-portal"))
from api.prepare_predictions import build_index
from api.predictions import extract_predictions, archive_path
from prediction_metadata import prepare


class PredictionTest(unittest.TestCase):
    def test_publication(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            pid = "isoforms~GeneA__iso1"
            archive = archive_path(root, "Brain", "isoforms")
            matrix = root / "scores.gz"
            with gzip.open(matrix, "wt") as handle:
                handle.write(f"phenotype_id\t001\t002\n{pid}\t0.03400\t-0.42\n")
            inputs = NS(stats=root / "stats", genes=root / "genes",
                        archives=[archive], inventories=[root / "ids"])
            outputs = NS(panel=root / "panel", stats=root / "published.gz", counts=root / "counts")
            params = NS(models="v5", cohort="round11_3",
                        tissues=["Brain"], modalities=["isoforms"])
            build_index(matrix, archive, modality="isoforms",
                        inventory=inputs.inventories[0])
            inputs.stats.write_text("tissue\tmodality\tphenotype_id\tgene_id\n"
                                    f"Brain\tisoforms\t{pid}\tGeneA\n")
            inputs.genes.write_text("gene_id\nGeneA\nB\n")
            prepare(inputs, outputs, params)
            self.assertEqual(json.loads(outputs.panel.read_text()), {
                "models": "v5", "cohort": "round11_3", "round": "11.3",
                "rat_count": 2, "gene_count": 1, "phenotype_count": 1,
            })
            self.assertTrue(outputs.counts.read_text().endswith("GeneA\t1\nB\t0\n"))
            result = extract_predictions(root, ["GeneA"], ["002", "001"], ["Brain"], ["isoforms"])
            row, = result["predictions"]
            self.assertEqual((row["phenotypeId"], row["values"]), (pid, ["-0.42", "0.03400"]))
            inputs.inventories[0].write_text("wrong\n")
            with self.assertRaisesRegex(ValueError, "Matrix and model IDs"):
                prepare(inputs, outputs, params)
