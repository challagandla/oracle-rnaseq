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
from dataclasses import dataclass
from pathlib import Path
import logging
sys.path.insert(0, str(Path(__file__).parent))
from utils import setup_logging  # noqa: E402


@dataclass(frozen=True)
class StrandCall:
    label: str
    forward_fraction: float
    reverse_fraction: float
    determined_fraction: float
    confidence: str


def parse_fractions(text: str) -> tuple[float, float]:
    number = r"([0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)"
    fwd = re.search(r'"1\+\+,1--,2\+-,2-\+":\s*' + number, text)
    rev = re.search(r'"1\+-,1-\+,2\+\+,2--":\s*' + number, text)
    if not fwd or not rev:
        raise ValueError("RSeQC output does not contain both expected orientation fractions")
    f, r = float(fwd.group(1)), float(rev.group(1))
    if not (0 <= f <= 1 and 0 <= r <= 1 and f + r <= 1.05):
        raise ValueError(f"invalid RSeQC orientation fractions: forward={f}, reverse={r}")
    return f, r


def classify(text: str) -> StrandCall:
    f, r = parse_fractions(text)
    determined = f + r
    if determined < 0.5:
        return StrandCall("ambiguous", f, r, determined, "low_determined_fraction")
    if f >= 0.8 and f > r:
        return StrandCall("forward", f, r, determined, "high")
    if r >= 0.8 and r > f:
        return StrandCall("reverse", f, r, determined, "high")
    if determined >= 0.8 and abs(f - r) <= 0.2:
        return StrandCall("unstranded", f, r, determined, "high")
    return StrandCall("ambiguous", f, r, determined, "conflicting_orientation_fractions")


def main(snakemake) -> None:  # type: ignore[no-untyped-def]
    setup_logging(snakemake.log[0])
    override = snakemake.params.override
    rows = []
    for f in snakemake.input.per_sample:
        sample = Path(f).name.replace(".infer_experiment.txt", "")
        text = Path(f).read_text(encoding="utf-8")
        if override != "auto":
            try:
                inferred = classify(text)
                forward = inferred.forward_fraction
                reverse = inferred.reverse_fraction
                determined = inferred.determined_fraction
            except ValueError:
                forward = reverse = determined = float("nan")
            call = StrandCall(override, forward, reverse, determined, "override")
        else:
            call = classify(text)
            if call.label == "ambiguous":
                raise ValueError(
                    f"Ambiguous strandedness for {sample}: forward={call.forward_fraction:.4f}, "
                    f"reverse={call.reverse_fraction:.4f}, determined={call.determined_fraction:.4f}. "
                    "Inspect the RSeQC output and set strandedness explicitly in config if justified."
                )
        rows.append((sample, call))

    labels = {call.label for _, call in rows}
    if override == "auto" and len(labels) > 1:
        logging.warning(
            "Mixed library orientations were inferred across samples: %s. "
            "Confirm that these samples truly used different library preparations.",
            ", ".join(sorted(labels)),
        )

    flag_map = {
        "unstranded": ("0", "NONE", ""),
        "forward": ("1", "FIRST_READ_TRANSCRIPTION_STRAND", "--fr"),
        "reverse": ("2", "SECOND_READ_TRANSCRIPTION_STRAND", "--rf"),
    }
    with open(snakemake.output.tsv, "w", encoding="utf-8") as out:
        out.write(
            "sample_id\tstrandedness\tforward_fraction\treverse_fraction\t"
            "determined_fraction\tconfidence\tfeaturecounts_flag\tpicard_flag\tstringtie_flag\n"
        )
        for sample, call in rows:
            fc_flag, picard_flag, stringtie_flag = flag_map[call.label]
            out.write(
                f"{sample}\t{call.label}\t{call.forward_fraction:.6g}\t"
                f"{call.reverse_fraction:.6g}\t{call.determined_fraction:.6g}\t"
                f"{call.confidence}\t{fc_flag}\t{picard_flag}\t{stringtie_flag}\n"
            )


if "snakemake" in globals():
    main(snakemake)  # type: ignore[name-defined]  # noqa: F821
