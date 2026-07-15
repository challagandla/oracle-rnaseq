"""Write the fully merged Snakemake config used for this run."""

from pathlib import Path

import yaml


def main(snakemake) -> None:  # type: ignore[no-untyped-def]
    destination = Path(snakemake.output.config)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(dict(snakemake.config), handle, sort_keys=False)


if "snakemake" in globals():
    main(snakemake)  # type: ignore[name-defined]  # noqa: F821
