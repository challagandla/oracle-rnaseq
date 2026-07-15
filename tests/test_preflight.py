import unittest
import warnings
from copy import deepcopy

import pandas as pd

from workflow.lib.preflight import PreflightError, validate_project


def valid_inputs():
    samples = pd.DataFrame(
        {
            "sample_id": ["ctrl_1", "ctrl_2", "ctrl_3", "case_1", "case_2", "case_3"],
            "fastq_r1": [f"data/sample_{i}_R1.fastq.gz" for i in range(6)],
            "fastq_r2": [f"data/sample_{i}_R2.fastq.gz" for i in range(6)],
            "condition": ["control"] * 3 + ["treated"] * 3,
            "age": [40, 42, 44, 41, 43, 45],
        }
    )
    config = {
        "samples_tsv": "config/samples.tsv",
        "species_yaml": "config/species.yaml",
        "results_dir": "results",
        "species": "human",
        "threads": {},
        "fastp": {},
        "fastq_screen": {},
        "star": {},
        "strandedness": "auto",
        "featurecounts": {"attribute": "gene_id"},
        "salmon": {},
        "stringtie": {},
        "de": {
            "design_formula": "~ age + condition",
            "primary_factor": "condition",
            "continuous_covariates": ["age"],
            "reference_level": "control",
            "comparisons": [
                {
                    "name": "treated_vs_control",
                    "factor": "condition",
                    "numerator": "treated",
                    "denominator": "control",
                }
            ],
        },
        "enrichment": {"gene_id_type": "ENSEMBL"},
    }
    species = {
        "human": {
            key: key
            for key in (
                "star_index",
                "fasta",
                "gtf",
                "refflat",
                "transcripts_fasta",
                "salmon_index",
                "tx2gene",
                "bed12",
                "orgdb",
                "kegg_org",
                "assembly",
            )
        }
    }
    return config, species, samples


class PreflightTests(unittest.TestCase):
    def test_valid_balanced_project(self):
        config, species, samples = valid_inputs()
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            validate_project(config, species, samples)

    def test_reused_fastq_is_rejected(self):
        config, species, samples = valid_inputs()
        samples.loc[1, "fastq_r1"] = samples.loc[0, "fastq_r1"]
        with self.assertRaisesRegex(PreflightError, "FASTQ paths are reused"):
            validate_project(config, species, samples)

    def test_missing_contrast_level_is_rejected(self):
        config, species, samples = valid_inputs()
        config = deepcopy(config)
        config["de"]["comparisons"][0]["numerator"] = "absent"
        with self.assertRaisesRegex(PreflightError, "has 0 sample"):
            validate_project(config, species, samples)

    def test_non_numeric_continuous_covariate_is_rejected(self):
        config, species, samples = valid_inputs()
        samples["age"] = samples["age"].astype(object)
        samples.loc[2, "age"] = "unknown"
        with self.assertRaisesRegex(PreflightError, "non-numeric"):
            validate_project(config, species, samples)


if __name__ == "__main__":
    unittest.main()
