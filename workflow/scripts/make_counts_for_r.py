"""Merge per-sample featureCounts outputs into a single genes-x-samples matrix.

featureCounts output has 6 metadata columns (Geneid Chr Start End Strand Length)
then 1 count column per BAM. We extract Geneid + count, rename column to
sample_id (the BAM stem), and outer-join across samples.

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
    for f in snakemake.input.per_sample:
        df = pd.read_csv(f, sep="\t", comment="#")
        sample = Path(f).name.replace(".featureCounts.txt", "")
        count_col = df.columns[-1]                     # last column is the count
        df = df[["Geneid", count_col]].rename(columns={count_col: sample})
        frames.append(df.set_index("Geneid"))
    merged = pd.concat(frames, axis=1).fillna(0).astype(int)
    merged.index.name = "gene_id"
    merged.to_csv(snakemake.output.counts, sep="\t")


main(snakemake)  # type: ignore[name-defined]  # noqa: F821
