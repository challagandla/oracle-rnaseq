"""Shared configuration, validation, and accessors for the production DAG."""

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd
import yaml


WORKFLOW_DIR = Path(workflow.basedir)
sys.path.insert(0, str(WORKFLOW_DIR / "lib"))
from preflight import validate_project  # noqa: E402


with open(config["species_yaml"], encoding="utf-8") as handle:
    SPECIES_CFG = yaml.safe_load(handle)

SPECIES = config["species"]

SAMPLES = pd.read_csv(
    config["samples_tsv"], sep="\t", dtype=str, comment="#", keep_default_na=False
)
validate_project(config, SPECIES_CFG, SAMPLES)
REF = SPECIES_CFG[SPECIES]
SAMPLES = SAMPLES.set_index("sample_id", drop=False)
SAMPLE_IDS = SAMPLES["sample_id"].tolist()

RESULTS = Path(config["results_dir"])
CONFIG_SOURCES = list(dict.fromkeys(map(str, workflow.configfiles)))
CONFIG_DIGEST = hashlib.sha256(
    json.dumps(config, sort_keys=True, separators=(",", ":")).encode("utf-8")
).hexdigest()


def fastq_r1(wildcards):
    return SAMPLES.at[wildcards.sample, "fastq_r1"]


def fastq_r2(wildcards):
    return SAMPLES.at[wildcards.sample, "fastq_r2"]


def contamination_outputs():
    if not config.get("fastq_screen", {}).get("enabled", False):
        return []
    return (
        expand(str(RESULTS / "qc/fastq_screen/{sample}_R1_screen.txt"), sample=SAMPLE_IDS)
        + expand(str(RESULTS / "qc/fastq_screen/{sample}_R2_screen.txt"), sample=SAMPLE_IDS)
    )


def salmon_quant_inputs():
    if not config.get("de", {}).get("use_salmon", False):
        return []
    return expand(str(RESULTS / "salmon/{sample}/quant.sf"), sample=SAMPLE_IDS)
