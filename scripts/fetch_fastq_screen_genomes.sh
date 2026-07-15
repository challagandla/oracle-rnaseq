#!/usr/bin/env bash
# Replicate `fastq_screen --get_genomes` (broken upstream in 0.15 due to a 302
# redirect that drops a '/'), by recursively mirroring the Babraham panel and
# rewriting the conf placeholder to an absolute path.
set -euo pipefail

DEST="${1:-resources/fastq_screen}"
BASE="https://www.bioinformatics.babraham.ac.uk/projects/fastq_screen/Genome_Data/FastQ_Screen_Genomes/"
GENOMES_DIR="${DEST}/FastQ_Screen_Genomes"
CONF="${GENOMES_DIR}/fastq_screen.conf"

mkdir -p "${DEST}"

# -r recursive, -np stay under this dir, -nH/--cut-dirs strip the URL prefix so
# files land at resources/fastq_screen/FastQ_Screen_Genomes/<Genome>/...,
# -c resume partial files, reject the sortable index.html?... listing pages.
wget -r -np -nH --cut-dirs=3 -c -e robots=off \
     --reject "index.html*" \
     -P "${DEST}" "${BASE}"

test -f "${CONF}" || { echo "ERROR: conf not downloaded: ${CONF}" >&2; exit 1; }

# get_genomes rewrites [FastQ_Screen_Genomes_Path] to the absolute install dir.
ABS="$(cd "${GENOMES_DIR}" && pwd)"
sed -i "s#\[FastQ_Screen_Genomes_Path\]#${ABS}#g" "${CONF}"

echo "=== DATABASE entries ==="
grep -E "^DATABASE" "${CONF}"
echo "=== total panel size ==="
du -sh "${GENOMES_DIR}"
echo "OK: ${CONF}"
