#!/usr/bin/env bash
# Download and index reference genomes for the ORACLE RNA-seq pipeline.
# Usage:
#   bash prepare_references.sh human           # one species
#   bash prepare_references.sh human mouse rat # multiple
#   THREADS=16 bash prepare_references.sh human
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
for cmd in wget gzip samtools STAR salmon python3 gtfToGenePred genePredToBed liftOver; do
    command -v "$cmd" >/dev/null 2>&1 || die "'$cmd' not found — run bash setup.sh, then use prepare_references.sh."
done

# ---------- helpers ----------
dl() {
    local url="$1" dest="$2" part="${2}.part"
    if [[ -s "$dest" ]]; then
        log "  already present: $dest"
    else
        log "  downloading $url"
        wget -c -q --show-progress -O "$part" "$url"
        [[ -s "$part" ]] || die "Download produced an empty file: $url"
        mv -f -- "$part" "$dest"
    fi
}

decompress_if_gz() {
    local gz="$1" out="$2" part="${2}.part"
    if [[ -s "$out" ]]; then
        log "  already decompressed: $out"
        return
    fi
    gzip -t "$gz" || die "Compressed reference is incomplete or corrupt; remove it and rerun: $gz"
    log "  decompressing $gz"
    gzip -dc "$gz" > "$part"
    [[ -s "$part" ]] || die "Decompression produced an empty file: $gz"
    mv -f -- "$part" "$out"
}

make_chromsizes() {
    local fa="$1" out="$2" part="${2}.part"
    [[ -s "$out" ]] && { log "  chrom.sizes already present"; return; }
    samtools faidx "$fa"
    cut -f1,2 "${fa}.fai" > "$part"
    [[ -s "$part" ]] || die "Could not derive chromosome sizes from $fa"
    mv -f -- "$part" "$out"
    log "  chrom.sizes written: $out"
}

make_bed12() {
    local gtf="$1" out="$2"
    [[ -s "$out" ]] && { log "  BED12 already present"; return; }
    local tmp_gp tmp_bed
    tmp_gp=$(mktemp "${out}.genepred.XXXXXX")
    tmp_bed=$(mktemp "${out}.part.XXXXXX")
    gtfToGenePred -genePredExt "$gtf" "$tmp_gp"
    genePredToBed "$tmp_gp" "$tmp_bed"
    [[ -s "$tmp_bed" ]] || die "Could not derive BED12 from $gtf"
    mv -f -- "$tmp_bed" "$out"
    rm -f -- "$tmp_gp"
    log "  BED12 written: $out"
}

make_tx2gene() {
    # Extract TXNAME<tab>GENEID from GTF transcript lines.
    # Works for GENCODE (transcript_id / gene_id) and Ensembl GTF.
    local gtf="$1" out="$2" part="${2}.part"
    [[ -s "$out" ]] && { log "  tx2gene already present"; return; }
    python3 - "$gtf" "$part" <<'PY'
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
            transcript, gene = tid.group(1), gid.group(1)
            tv = re.search(r'transcript_version "([^"]+)"', line)
            gv = re.search(r'gene_version "([^"]+)"', line)
            if tv and "." not in transcript:
                transcript = f"{transcript}.{tv.group(1)}"
            if gv and "." not in gene:
                gene = f"{gene}.{gv.group(1)}"
            previous = pairs.setdefault(transcript, gene)
            if previous != gene:
                raise SystemExit(f"Conflicting gene assignments for transcript {transcript}")
if not pairs:
    raise SystemExit(f"No transcript-to-gene pairs found in {gtf}")
with open(out, 'w') as fh:
    for t, g in sorted(pairs.items()):
        fh.write(f"{t}\t{g}\n")
print(f"tx2gene: {len(pairs)} transcripts", flush=True)
PY
    [[ -s "$part" ]] || die "Could not derive tx2gene from $gtf"
    mv -f -- "$part" "$out"
    log "  tx2gene written: $out"
}

build_star_index() {
    local fa="$1" gtf="$2" idx="$3" overhang="${4:-149}"
    if [[ -s "$idx/SA" && -s "$idx/SAindex" && -s "$idx/Genome" ]]; then
        log "  STAR index already built"
        return
    fi
    log "  building STAR index (genome length matters — uses --genomeSAindexNbases 14 for small genomes)"
    (
        set -e
        local parent tmp
        parent=$(dirname "$idx")
        mkdir -p "$parent"
        tmp=$(mktemp -d "${parent}/.star-index.XXXXXX")
        trap 'rm -rf -- "$tmp"' EXIT
        STAR --runMode genomeGenerate \
             --genomeDir "$tmp" \
             --genomeFastaFiles "$fa" \
             --sjdbGTFfile "$gtf" \
             --sjdbOverhang "$overhang" \
             --runThreadN "$THREADS" \
             --genomeSAindexNbases 14
        [[ -s "$tmp/SA" ]] || die "STAR did not create a complete index"
        rm -rf -- "$idx"
        mv -- "$tmp" "$idx"
        trap - EXIT
    )
    log "  STAR index done: $idx"
}

build_salmon_index() {
    local tx="$1" genome="$2" idx="$3" flavor="${4:-ensembl}"
    if [[ -d "$idx" && -s "$idx/info.json" ]]; then log "  Salmon index already built"; return; fi
    log "  building Salmon decoy-aware index"
    (
        set -e
        local parent tmp decoy_list gentrome
        local -a flavor_args=()
        parent=$(dirname "$idx")
        mkdir -p "$parent"
        tmp=$(mktemp -d "${parent}/.salmon-index.XXXXXX")
        trap 'rm -rf -- "$tmp"' EXIT
        decoy_list="$tmp/decoys.txt"
        gentrome="$tmp/gentrome.fa"
        grep '^>' "$genome" | cut -d' ' -f1 | tr -d '>' > "$decoy_list"
        [[ -s "$decoy_list" ]] || die "No genome decoys could be read from $genome"
        cat "$tx" "$genome" > "$gentrome"
        [[ "$flavor" == "gencode" ]] && flavor_args+=(--gencode)
        salmon index \
            --transcripts "$gentrome" \
            --decoys "$decoy_list" \
            --index "$tmp/index" \
            --threads "$THREADS" \
            "${flavor_args[@]}"
        [[ -s "$tmp/index/info.json" ]] || die "Salmon did not create a complete index"
        rm -rf -- "$idx"
        mv -- "$tmp/index" "$idx"
    )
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
                       "${d}/salmon_index" gencode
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
    if [[ ! -s "${d}/mm39_HouseKeepingGenes.bed" || \
          ! -f "${d}/mm39_HouseKeepingGenes.bed.complete" ]]; then
        local mapped_part unmapped_part
        log "  lifting mm10 housekeeping BED → mm39 via UCSC liftOver"
        dl "https://sourceforge.net/projects/rseqc/files/BED/Mouse_Mus_musculus/mm10_HouseKeepingGenes.bed.gz/download" \
           "${d}/mm10_HouseKeepingGenes.bed.gz"
        decompress_if_gz "${d}/mm10_HouseKeepingGenes.bed.gz" "${d}/mm10_HouseKeepingGenes.bed"
        dl "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz" \
           "${d}/mm10ToMm39.over.chain.gz"
        decompress_if_gz "${d}/mm10ToMm39.over.chain.gz" "${d}/mm10ToMm39.over.chain"
        mapped_part=$(mktemp "${d}/mm39_HouseKeepingGenes.bed.part.XXXXXX")
        unmapped_part=$(mktemp "${d}/mm39_HouseKeepingGenes.unmapped.bed.part.XXXXXX")
        if ! liftOver "${d}/mm10_HouseKeepingGenes.bed" \
                      "${d}/mm10ToMm39.over.chain" \
                      "$mapped_part" "$unmapped_part"; then
            rm -f -- "$mapped_part" "$unmapped_part"
            die "UCSC liftOver failed while creating the mm39 housekeeping BED"
        fi
        [[ -s "$mapped_part" ]] || die "UCSC liftOver produced an empty mm39 housekeeping BED"
        mv -f -- "$mapped_part" "${d}/mm39_HouseKeepingGenes.bed"
        mv -f -- "$unmapped_part" "${d}/mm39_HouseKeepingGenes.unmapped.bed"
        touch "${d}/mm39_HouseKeepingGenes.bed.complete"
    fi

    build_star_index  "${d}/GRCm39.primary_assembly.genome.fa" \
                      "${d}/gencode.vM34.primary_assembly.annotation.gtf" \
                      "${d}/star_index"
    build_salmon_index "${d}/gencode.vM34.transcripts.fa" \
                       "${d}/GRCm39.primary_assembly.genome.fa" \
                       "${d}/salmon_index" gencode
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
