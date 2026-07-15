"""Merge per-sample featureCounts outputs into a single genes-x-samples matrix.

featureCounts output has 6 metadata columns (Geneid Chr Start End Strand Length)
then 1 count column per BAM. We extract Geneid + count, rename column to
sample_id (the table filename), and require the same gene set in every sample.

Note: no `from __future__ import annotations` — Snakemake injects its `script:`
preamble above the module body, so a `__future__` import would no longer be the
first statement (SyntaxError). The single `-> None` annotation needs no future.
"""
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from utils import setup_logging  # noqa: E402


def main(snakemake) -> None:  # type: ignore[no-untyped-def]
    setup_logging(snakemake.log[0])
    frames = []
    expected_genes = None
    seen_samples = set()
    for f in snakemake.input.per_sample:
        df = pd.read_csv(f, sep="\t", comment="#")
        sample = Path(f).name.replace(".featureCounts.txt", "")
        if sample in seen_samples:
            raise ValueError(f"duplicate featureCounts sample: {sample}")
        seen_samples.add(sample)
        if "Geneid" not in df.columns or df.shape[1] < 2:
            raise ValueError(f"malformed featureCounts table: {f}")
        if df["Geneid"].isna().any() or df["Geneid"].duplicated().any():
            raise ValueError(f"featureCounts table has missing or duplicate Geneid values: {f}")
        genes = df["Geneid"].astype(str).tolist()
        if expected_genes is None:
            expected_genes = genes
        elif set(genes) != set(expected_genes):
            missing = len(set(expected_genes).difference(genes))
            extra = len(set(genes).difference(expected_genes))
            raise ValueError(
                f"featureCounts gene set mismatch for {sample}: {missing} missing, {extra} extra"
            )
        count_col = df.columns[-1]                     # last column is the count
        counts = pd.to_numeric(df[count_col], errors="raise")
        if (counts < 0).any() or ((counts % 1) != 0).any():
            raise ValueError(f"non-integer or negative counts in {f}")
        df[count_col] = counts.astype("int64")
        df = df[["Geneid", count_col]].rename(columns={count_col: sample})
        frames.append(df.set_index("Geneid").reindex(expected_genes))
    if not frames:
        raise ValueError("no featureCounts tables were supplied")
    merged = pd.concat(frames, axis=1).astype("int64")
    merged.index.name = "gene_id"
    merged.to_csv(snakemake.output.counts, sep="\t")


if "snakemake" in globals():
    main(snakemake)  # type: ignore[name-defined]  # noqa: F821
