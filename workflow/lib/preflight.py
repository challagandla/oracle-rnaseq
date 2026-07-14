"""Fast, deterministic validation for the ORACLE RNA-seq project inputs."""

from __future__ import annotations

import re
import warnings
from collections.abc import Mapping
from pathlib import Path

import pandas as pd


SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9_]+$")
COMPARISON_NAME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


class PreflightError(ValueError):
    """Raised when the requested analysis is internally inconsistent."""


def _require_mapping(value: object, label: str) -> Mapping:
    if not isinstance(value, Mapping):
        raise PreflightError(f"{label} must be a YAML mapping.")
    return value


def _missing_text(series: pd.Series) -> pd.Series:
    return series.isna() | series.astype(str).str.strip().eq("")


def validate_project(
    config: Mapping,
    species_configs: Mapping,
    samples: pd.DataFrame,
) -> None:
    """Validate configuration and cohort semantics before building the DAG.

    File existence remains Snakemake's responsibility. This function catches
    mistakes that would otherwise create a valid-looking but unintended cohort
    or statistical comparison.
    """

    required_top = {
        "samples_tsv",
        "species_yaml",
        "results_dir",
        "species",
        "threads",
        "fastp",
        "fastq_screen",
        "star",
        "strandedness",
        "featurecounts",
        "salmon",
        "stringtie",
        "de",
        "enrichment",
    }
    missing_top = sorted(required_top.difference(config))
    if missing_top:
        raise PreflightError(
            "config is missing required keys: " + ", ".join(missing_top)
        )

    species = str(config["species"])
    if species not in species_configs:
        known = ", ".join(sorted(map(str, species_configs)))
        raise PreflightError(f"Unknown species '{species}'. Available species: {known}")

    ref = _require_mapping(species_configs[species], f"species config '{species}'")
    required_ref = {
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
    }
    missing_ref = sorted(required_ref.difference(ref))
    if missing_ref:
        raise PreflightError(
            f"species '{species}' is missing reference keys: "
            + ", ".join(missing_ref)
        )

    required_columns = {"sample_id", "fastq_r1", "fastq_r2"}
    missing_columns = sorted(required_columns.difference(samples.columns))
    if missing_columns:
        raise PreflightError(
            "sample sheet is missing required columns: " + ", ".join(missing_columns)
        )
    if samples.empty:
        raise PreflightError("sample sheet has no data rows.")

    for column in sorted(required_columns):
        bad = _missing_text(samples[column])
        if bad.any():
            rows = ", ".join(map(str, samples.index[bad].to_list()))
            raise PreflightError(f"sample sheet column '{column}' is empty at row(s): {rows}")

    sample_ids = samples["sample_id"].astype(str)
    invalid_ids = sorted({sample for sample in sample_ids if not SAMPLE_ID_RE.fullmatch(sample)})
    if invalid_ids:
        raise PreflightError(
            "sample_id values must match [A-Za-z0-9_]+; invalid: "
            + ", ".join(invalid_ids)
        )
    duplicates = sorted(sample_ids[sample_ids.duplicated(keep=False)].unique())
    if duplicates:
        raise PreflightError("duplicate sample_id values: " + ", ".join(duplicates))

    same_mates = samples["fastq_r1"].astype(str).eq(samples["fastq_r2"].astype(str))
    if same_mates.any():
        bad_samples = ", ".join(sample_ids[same_mates])
        raise PreflightError(f"R1 and R2 point to the same file for: {bad_samples}")

    fastq_paths = pd.concat(
        [samples["fastq_r1"].astype(str), samples["fastq_r2"].astype(str)],
        ignore_index=True,
    )
    repeated_paths = sorted(fastq_paths[fastq_paths.duplicated(keep=False)].unique())
    if repeated_paths:
        raise PreflightError(
            "FASTQ paths are reused across sample/mate entries: " + ", ".join(repeated_paths)
        )

    if str(config["strandedness"]) not in {"auto", "unstranded", "forward", "reverse"}:
        raise PreflightError(
            "strandedness must be one of: auto, unstranded, forward, reverse"
        )

    de = _require_mapping(config["de"], "de")
    design_formula = str(de.get("design_formula", "")).strip()
    if not design_formula.startswith("~"):
        raise PreflightError("de.design_formula must be an R formula beginning with '~'.")

    primary_factor = str(de.get("primary_factor", "")).strip()
    if not primary_factor:
        raise PreflightError("de.primary_factor is required.")
    if primary_factor not in samples.columns:
        raise PreflightError(
            f"de.primary_factor '{primary_factor}' is not a sample-sheet column."
        )

    continuous = de.get("continuous_covariates") or []
    if not isinstance(continuous, list):
        raise PreflightError("de.continuous_covariates must be a YAML list.")
    unknown_continuous = sorted(set(map(str, continuous)).difference(samples.columns))
    if unknown_continuous:
        raise PreflightError(
            "continuous covariates are missing from the sample sheet: "
            + ", ".join(unknown_continuous)
        )
    for column in map(str, continuous):
        numeric = pd.to_numeric(samples[column], errors="coerce")
        if numeric.isna().any():
            raise PreflightError(
                f"continuous covariate '{column}' contains a missing or non-numeric value."
            )

    reference_level = de.get("reference_level")
    if reference_level is not None:
        levels = set(samples[primary_factor].astype(str))
        if str(reference_level) not in levels:
            raise PreflightError(
                f"reference level '{reference_level}' is absent from '{primary_factor}'."
            )

    batch_column = de.get("batch_column")
    if batch_column is not None and str(batch_column) not in samples.columns:
        raise PreflightError(
            f"de.batch_column '{batch_column}' is not a sample-sheet column."
        )

    comparisons = de.get("comparisons")
    if not isinstance(comparisons, list) or not comparisons:
        raise PreflightError("de.comparisons must contain at least one comparison.")
    seen_names: set[str] = set()
    for index, raw_comp in enumerate(comparisons, start=1):
        comp = _require_mapping(raw_comp, f"de.comparisons[{index}]")
        name = str(comp.get("name", "")).strip()
        if not name or not COMPARISON_NAME_RE.fullmatch(name):
            raise PreflightError(
                f"comparison {index} needs a filesystem-safe name matching [A-Za-z0-9_.-]+."
            )
        if name in seen_names:
            raise PreflightError(f"duplicate comparison name: {name}")
        seen_names.add(name)

        factor = str(comp.get("factor") or primary_factor)
        if factor in set(map(str, continuous)):
            raise PreflightError(
                f"comparison '{name}' uses continuous covariate '{factor}' as a categorical contrast."
            )
        if factor not in samples.columns:
            raise PreflightError(
                f"comparison '{name}' factor '{factor}' is not a sample-sheet column."
            )
        numerator = str(comp.get("numerator", ""))
        denominator = str(comp.get("denominator", ""))
        if not numerator or not denominator or numerator == denominator:
            raise PreflightError(
                f"comparison '{name}' needs different numerator and denominator levels."
            )
        values = samples[factor].astype(str)
        for level, role in ((numerator, "numerator"), (denominator, "denominator")):
            count = int(values.eq(level).sum())
            if count < 2:
                raise PreflightError(
                    f"comparison '{name}' {role} '{level}' has {count} sample(s); at least 2 are required."
                )
            if count < 3:
                warnings.warn(
                    f"comparison '{name}' {role} '{level}' has only {count} biological replicates; "
                    "three or more are strongly recommended.",
                    stacklevel=2,
                )

    featurecounts = _require_mapping(config["featurecounts"], "featurecounts")
    enrichment = _require_mapping(config["enrichment"], "enrichment")
    attribute = str(featurecounts.get("attribute", "")).lower()
    id_type = str(enrichment.get("gene_id_type", "")).upper()
    expected_id_type = {"gene_id": "ENSEMBL", "gene_name": "SYMBOL"}.get(attribute)
    if expected_id_type and id_type != expected_id_type:
        raise PreflightError(
            f"featurecounts.attribute '{attribute}' requires enrichment.gene_id_type "
            f"'{expected_id_type}', not '{id_type}'."
        )

    results_dir = str(config["results_dir"]).strip()
    if not results_dir or Path(results_dir) == Path("/"):
        raise PreflightError("results_dir must be a non-root output directory.")
