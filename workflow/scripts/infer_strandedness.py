"""Parse RSeQC infer_experiment.py outputs and emit a per-sample strandedness TSV.

infer_experiment.py output looks like:
    Fraction of reads explained by "1++,1--,2+-,2-+": 0.0124
    Fraction of reads explained by "1+-,1-+,2++,2--": 0.9836
Mapping:
    high "1++,1--,2+-,2-+" → forward (-s 1)
    high "1+-,1-+,2++,2--" → reverse (-s 2)
    both ~0.5 → unstranded (-s 0)

Note: no `from __future__ import annotations` here — Snakemake's `script:`
preamble is injected above the module body, which makes a `__future__` import
no longer the first statement and raises SyntaxError. The annotations below are
simple (str/None) and need no future import.
"""
import re
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from utils import setup_logging  # noqa: E402


def classify(text: str) -> str:
    fwd = re.search(r'"1\+\+,1--,2\+-,2-\+": ([0-9.]+)', text)
    rev = re.search(r'"1\+-,1-\+,2\+\+,2--": ([0-9.]+)', text)
    if not fwd or not rev:
        return "unstranded"
    f, r = float(fwd.group(1)), float(rev.group(1))
    if f > 0.8: return "forward"
    if r > 0.8: return "reverse"
    return "unstranded"


def main(snakemake) -> None:  # type: ignore[no-untyped-def]
    setup_logging(snakemake.log[0])
    override = snakemake.params.override
    rows = []
    for f in snakemake.input.per_sample:
        sample = Path(f).name.replace(".infer_experiment.txt", "")
        if override != "auto":
            stranded = override
        else:
            stranded = classify(Path(f).read_text())
        rows.append((sample, stranded))
    with open(snakemake.output.tsv, "w") as out:
        out.write("sample_id\tstrandedness\n")
        for s, k in rows:
            out.write(f"{s}\t{k}\n")


main(snakemake)  # type: ignore[name-defined]  # noqa: F821
