#!/usr/bin/env bash
# ORACLE RNA-seq env setup — one-command install.
set -euo pipefail
ENV_NAME="${ENV_NAME:-oracle-rnaseq}"

if command -v mamba >/dev/null 2>&1; then
    SOLVER=mamba
elif command -v micromamba >/dev/null 2>&1; then
    SOLVER=micromamba
else
    echo "Installing micromamba (no mamba/conda found)..."
    curl -L micro.mamba.pm/install.sh | bash
    SOLVER=micromamba
fi

$SOLVER env create -y -f environment.yml -n "${ENV_NAME}" || \
    $SOLVER env update -y -f environment.yml -n "${ENV_NAME}"
$SOLVER env export -n "${ENV_NAME}" --no-builds > environment.lock.yml

cat <<'EOM'

==> Conda environment ready.

Activate with:
    mamba activate oracle-rnaseq
or:
    micromamba activate oracle-rnaseq

R/Bioconductor packages are installed from environment.yml; no separate renv
restore step is required unless you intentionally add a project renv.lock.

Run from the repository root:
    snakemake -s workflow/Snakefile -n --configfile config/config.yaml
    snakemake -s workflow/Snakefile --cores 32 --configfile config/config.yaml --use-conda
EOM
