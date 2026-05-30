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

==> Conda env ready. Initialise R packages with:

    Rscript -e "if (!requireNamespace('renv', quietly=TRUE)) install.packages('renv'); renv::init(bare=TRUE); renv::snapshot()"

Then activate with: mamba activate oracle-rnaseq
EOM
