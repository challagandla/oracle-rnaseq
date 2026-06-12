#!/usr/bin/env bash
# Download and index reference genomes for the ORACLE RNA-seq pipeline.
# Usage:
#   bash resources/download_references.sh human           # one species
#   bash resources/download_references.sh human mouse rat # multiple
#   THREADS=16 bash resources/download_references.sh human
#
# Produces under resources/<species>/:
#   genome FASTA, GTF, transcripts FASTA, chrom sizes, BED12,
#   tx2gene TSV, STAR index, Salmon decoy-aware index,
#   RSeQC housekeeping BED.
# The Picard refFlat is built automatically per run by make_refflat rule.

set -euo pipefail

THREADS=${THREADS:-8}
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="${SCRIPT_DIR}"

log() { echo "[$(date '+%H:%M:%S')] $*" >&2; }
die() { echo "ERROR: $*" >&2; exit 1; }

# ---------- dependency check ----------
for cmd in wget samtools STAR salmon python3 gtfToGenePred genePredToBed; do
    command -v "$cmd" >/dev/null 2>&1 || die "'$cmd' not found — activate the conda env first."
done

# ---------- helpers ----------
dl() {
    local url="$1" dest="$2"
    if [[ -f "$dest" ]]; then
        log "  already present: $dest"
    else
        log "  downloading $url"
        wget -q --show-progress -O "$dest" "$url"
    fi
}

decompress_if_gz() {
    local gz="$1" out="$2"
    if [[ -f "$out" ]]; then
        log "  already decompressed: $out"
        return
    fi
    log "  decompressing $gz"
    gunzip -c "$gz" > "$out"
}

make_chromsizes() {
    local fa="$1" out="$2"
    [[ -f "$out" ]] && { log "  chrom.sizes already present"; return; }
    samtools faidx "$fa"
    cut -f1,2 "${fa}.fai" > "$out"
    log "  chrom.sizes written: $out"
}

make_bed12() {
    local gtf="$1" out="$2"
    [[ -f "$out" ]] && { log "  BED12 already present"; return; }
    local tmp
    tmp=$(mktemp /tmp/refgp_XXXXXX.gp)
    gtfToGenePred -genePredExt "$gtf" "$tmp"
    genePredToBed "$tmp" "$out"
    rm -f "$tmp"
    log "  BED12 written: $out"
}

make_tx2gene() {
    # Extract TXNAME<tab>GENEID from GTF transcript lines.
    # Works for GENCODE (transcript_id / gene_id) and Ensembl GTF.
    local gtf="$1" out="$2"
    [[ -f "$out" ]] && { log "  tx2gene already present"; return; }
    python3 - "$gtf" "$out" <<'PY'
import re, sys
gtf, out = sys.argv[1], sys.argv[2]
pairs = {}
with open(gtf) as fh:
    for line in fh:
        if line.startswith('#') or '\ttranscript\t' not in line:
            continue
        tid = re.search(r'transcript_id "([^"]+)"', line)
        gid = re.search(r'gene_id "([^"]+)"', line)
        if tid and gid:
            pairs[tid.group(1)] = gid.group(1)
with open(out, 'w') as fh:
    for t, g in pairs.items():
        fh.write(f"{t}\t{g}\n")
print(f"tx2gene: {len(pairs)} transcripts", flush=True)
PY
    log "  tx2gene written: $out"
}

build_star_index() {
    local fa="$1" gtf="$2" idx="$3" overhang="${4:-149}"
    if [[ -f "$idx/SA" ]]; then log "  STAR index already built"; return; fi
    mkdir -p "$idx"
    log "  building STAR index (genome length matters — uses --genomeSAindexNbases 14 for small genomes)"
    STAR --runMode genomeGenerate \
         --genomeDir "$idx" \
         --genomeFastaFiles "$fa" \
         --sjdbGTFfile "$gtf" \
         --sjdbOverhang "$overhang" \
         --runThreadN "$THREADS" \
         --genomeSAindexNbases 14
    log "  STAR index done: $idx"
}

build_salmon_index() {
    local tx="$1" genome="$2" idx="$3"
    if [[ -d "$idx" && -f "$idx/info.json" ]]; then log "  Salmon index already built"; return; fi
    local decoy_list
    decoy_list=$(mktemp /tmp/salmon_decoy_XXXXXX.txt)
    grep '^>' "$genome" | cut -d' ' -f1 | tr -d '>' > "$decoy_list"
    local gentrome
    gentrome=$(mktemp /tmp/gentrome_XXXXXX.fa)
    cat "$tx" "$genome" > "$gentrome"
    mkdir -p "$idx"
    log "  building Salmon decoy-aware index"
    salmon index \
        --transcripts "$gentrome" \
        --decoys "$decoy_list" \
        --index "$idx" \
        --threads "$THREADS"
    rm -f "$decoy_list" "$gentrome"
    log "  Salmon index done: $idx"
}

# ---------- species-specific blocks ----------

download_human() {
    local d="${BASE}/human"
    mkdir -p "$d"
    log "=== HUMAN (GRCh38 / GENCODE v46) ==="

    dl "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz" \
       "${d}/GRCh38.primary_assembly.genome.fa.gz"
    decompress_if_gz "${d}/GRCh38.primary_assembly.genome.fa.gz" \
                     "${d}/GRCh38.primary_assembly.genome.fa"

    dl "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.primary_assembly.annotation.gtf.gz" \
       "${d}/gencode.v46.primary_assembly.annotation.gtf.gz"
    decompress_if_gz "${d}/gencode.v46.primary_assembly.annotation.gtf.gz" \
                     "${d}/gencode.v46.primary_assembly.annotation.gtf"

    dl "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.transcripts.fa.gz" \
       "${d}/gencode.v46.transcripts.fa.gz"
    decompress_if_gz "${d}/gencode.v46.transcripts.fa.gz" \
                     "${d}/gencode.v46.transcripts.fa"

    make_chromsizes "${d}/GRCh38.primary_assembly.genome.fa" "${d}/hg38.chrom.sizes"
    make_bed12      "${d}/gencode.v46.primary_assembly.annotation.gtf" \
                    "${d}/gencode.v46.annotation.bed12"
    make_tx2gene    "${d}/gencode.v46.primary_assembly.annotation.gtf" \
                    "${d}/tx2gene_human.tsv"

    # RSeQC housekeeping BED (hg38)
    if [[ ! -f "${d}/hg38_HouseKeepingGenes.bed" ]]; then
        dl "https://sourceforge.net/projects/rseqc/files/BED/Human_Homo_sapiens/hg38_HouseKeepingGenes.bed.gz/download" \
           "${d}/hg38_HouseKeepingGenes.bed.gz"
        decompress_if_gz "${d}/hg38_HouseKeepingGenes.bed.gz" \
                         "${d}/hg38_HouseKeepingGenes.bed"
    fi

    build_star_index  "${d}/GRCh38.primary_assembly.genome.fa" \
                      "${d}/gencode.v46.primary_assembly.annotation.gtf" \
                      "${d}/star_index"
    build_salmon_index "${d}/gencode.v46.transcripts.fa" \
                       "${d}/GRCh38.primary_assembly.genome.fa" \
                       "${d}/salmon_index"
    log "=== HUMAN done ==="
}

download_mouse() {
    local d="${BASE}/mouse"
    mkdir -p "$d"
    log "=== MOUSE (GRCm39 / GENCODE vM34) ==="

    dl "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M34/GRCm39.primary_assembly.genome.fa.gz" \
       "${d}/GRCm39.primary_assembly.genome.fa.gz"
    decompress_if_gz "${d}/GRCm39.primary_assembly.genome.fa.gz" \
                     "${d}/GRCm39.primary_assembly.genome.fa"

    dl "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M34/gencode.vM34.primary_assembly.annotation.gtf.gz" \
       "${d}/gencode.vM34.primary_assembly.annotation.gtf.gz"
    decompress_if_gz "${d}/gencode.vM34.primary_assembly.annotation.gtf.gz" \
                     "${d}/gencode.vM34.primary_assembly.annotation.gtf"

    dl "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M34/gencode.vM34.transcripts.fa.gz" \
       "${d}/gencode.vM34.transcripts.fa.gz"
    decompress_if_gz "${d}/gencode.vM34.transcripts.fa.gz" \
                     "${d}/gencode.vM34.transcripts.fa"

    make_chromsizes "${d}/GRCm39.primary_assembly.genome.fa" "${d}/mm39.chrom.sizes"
    make_bed12      "${d}/gencode.vM34.primary_assembly.annotation.gtf" \
                    "${d}/gencode.vM34.annotation.bed12"
    make_tx2gene    "${d}/gencode.vM34.primary_assembly.annotation.gtf" \
                    "${d}/tx2gene_mouse.tsv"

    # mm39 housekeeping BED — liftover from mm10 RSeQC set using UCSC chain
    if [[ ! -f "${d}/mm39_HouseKeepingGenes.bed" ]]; then
        if command -v liftOver >/dev/null 2>&1; then
            log "  lifting mm10 housekeeping BED → mm39 via UCSC liftOver"
            dl "https://sourceforge.net/projects/rseqc/files/BED/Mouse_Mus_musculus/mm10_HouseKeepingGenes.bed.gz/download" \
               "${d}/mm10_HouseKeepingGenes.bed.gz"
            decompress_if_gz "${d}/mm10_HouseKeepingGenes.bed.gz" "${d}/mm10_HouseKeepingGenes.bed"
            dl "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz" \
               "${d}/mm10ToMm39.over.chain.gz"
            gunzip -kf "${d}/mm10ToMm39.over.chain.gz"
            liftOver "${d}/mm10_HouseKeepingGenes.bed" \
                     "${d}/mm10ToMm39.over.chain" \
                     "${d}/mm39_HouseKeepingGenes.bed" \
                     "${d}/mm39_HouseKeepingGenes.unmapped.bed"
        else
            log "  liftOver not found; using BED12 as housekeeping BED fallback for mm39"
            cp "${d}/gencode.vM34.annotation.bed12" "${d}/mm39_HouseKeepingGenes.bed"
        fi
    fi

    build_star_index  "${d}/GRCm39.primary_assembly.genome.fa" \
                      "${d}/gencode.vM34.primary_assembly.annotation.gtf" \
                      "${d}/star_index"
    build_salmon_index "${d}/gencode.vM34.transcripts.fa" \
                       "${d}/GRCm39.primary_assembly.genome.fa" \
                       "${d}/salmon_index"
    log "=== MOUSE done ==="
}

download_rat() {
    local d="${BASE}/rat"
    mkdir -p "$d"
    log "=== RAT (mRatBN7.2 / Ensembl 112) ==="

    # NB: rat at Ensembl 112 has no combined primary_assembly FASTA (only per-chr);
    # use dna.toplevel (whole assembly) instead.
    dl "https://ftp.ensembl.org/pub/release-112/fasta/rattus_norvegicus/dna/Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa.gz" \
       "${d}/mRatBN7.2.fa.gz"
    decompress_if_gz "${d}/mRatBN7.2.fa.gz" "${d}/mRatBN7.2.fa"

    dl "https://ftp.ensembl.org/pub/release-112/gtf/rattus_norvegicus/Rattus_norvegicus.mRatBN7.2.112.gtf.gz" \
       "${d}/Rattus_norvegicus.mRatBN7.2.112.gtf.gz"
    decompress_if_gz "${d}/Rattus_norvegicus.mRatBN7.2.112.gtf.gz" \
                     "${d}/Rattus_norvegicus.mRatBN7.2.112.gtf"

    dl "https://ftp.ensembl.org/pub/release-112/fasta/rattus_norvegicus/cdna/Rattus_norvegicus.mRatBN7.2.cdna.all.fa.gz" \
       "${d}/Rattus_norvegicus.mRatBN7.2.cdna.all.fa.gz"
    decompress_if_gz "${d}/Rattus_norvegicus.mRatBN7.2.cdna.all.fa.gz" \
                     "${d}/Rattus_norvegicus.mRatBN7.2.cdna.all.fa"

    make_chromsizes "${d}/mRatBN7.2.fa" "${d}/rn7.chrom.sizes"
    make_bed12      "${d}/Rattus_norvegicus.mRatBN7.2.112.gtf" \
                    "${d}/Rattus_norvegicus.mRatBN7.2.bed12"
    make_tx2gene    "${d}/Rattus_norvegicus.mRatBN7.2.112.gtf" \
                    "${d}/tx2gene_rat.tsv"

    # rn7 housekeeping BED — use full BED12 as proxy (no pre-built set available)
    if [[ ! -f "${d}/rn7_HouseKeepingGenes.bed" ]]; then
        log "  no pre-built rn7 housekeeping BED; copying BED12 as proxy"
        cp "${d}/Rattus_norvegicus.mRatBN7.2.bed12" "${d}/rn7_HouseKeepingGenes.bed"
    fi

    build_star_index  "${d}/mRatBN7.2.fa" \
                      "${d}/Rattus_norvegicus.mRatBN7.2.112.gtf" \
                      "${d}/star_index"
    build_salmon_index "${d}/Rattus_norvegicus.mRatBN7.2.cdna.all.fa" \
                       "${d}/mRatBN7.2.fa" \
                       "${d}/salmon_index"
    log "=== RAT done ==="
}

# ---------- main ----------
[[ $# -lt 1 ]] && die "Usage: $0 human [mouse] [rat]"

for species in "$@"; do
    case "$species" in
        human) download_human ;;
        mouse) download_mouse ;;
        rat)   download_rat   ;;
        *)     die "Unknown species '$species'. Valid: human mouse rat" ;;
    esac
done

log "All requested species downloaded. Paths match config/species.yaml defaults."
