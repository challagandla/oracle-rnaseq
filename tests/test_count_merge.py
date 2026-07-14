import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from workflow.scripts.make_counts_for_r import main


def write_featurecounts(path, genes, counts):
    pd.DataFrame(
        {
            "Geneid": genes,
            "Chr": ["1"] * len(genes),
            "Start": range(1, len(genes) + 1),
            "End": range(2, len(genes) + 2),
            "Strand": ["+"] * len(genes),
            "Length": [100] * len(genes),
            "sample.bam": counts,
        }
    ).to_csv(path, sep="\t", index=False)


class CountMergeTests(unittest.TestCase):
    def test_gene_order_is_normalised_without_filling_missing_counts(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "sample_a.featureCounts.txt"
            second = root / "sample_b.featureCounts.txt"
            write_featurecounts(first, ["g1", "g2"], [10, 20])
            write_featurecounts(second, ["g2", "g1"], [30, 40])
            output = root / "counts.tsv"
            snakemake = SimpleNamespace(
                input=SimpleNamespace(per_sample=[str(first), str(second)]),
                output=SimpleNamespace(counts=str(output)),
                log=[str(root / "merge.log")],
            )
            main(snakemake)
            observed = pd.read_csv(output, sep="\t", index_col=0)
            self.assertEqual(observed.index.tolist(), ["g1", "g2"])
            self.assertEqual(observed.loc["g1", "sample_b"], 40)

    def test_mismatched_gene_sets_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first = root / "sample_a.featureCounts.txt"
            second = root / "sample_b.featureCounts.txt"
            write_featurecounts(first, ["g1", "g2"], [10, 20])
            write_featurecounts(second, ["g1", "g3"], [30, 40])
            snakemake = SimpleNamespace(
                input=SimpleNamespace(per_sample=[str(first), str(second)]),
                output=SimpleNamespace(counts=str(root / "counts.tsv")),
                log=[str(root / "merge.log")],
            )
            with self.assertRaisesRegex(ValueError, "gene set mismatch"):
                main(snakemake)


if __name__ == "__main__":
    unittest.main()
