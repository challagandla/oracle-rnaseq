# How to run

## 1. Prepare references (one-time per species)

```bash
# Download a primary-assembly FASTA + GTF (e.g. GENCODE for human/mouse,
# Ensembl for rat). Build STAR + Salmon indices.

# STAR index (example, mouse mm39):
STAR --runMode genomeGenerate \
     --genomeDir resources/mouse/star_index \
     --genomeFastaFiles resources/mouse/GRCm39.primary_assembly.genome.fa \
     --sjdbGTFfile     resources/mouse/gencode.vM34.primary_assembly.annotation.gtf \
     --sjdbOverhang 100 --runThreadN 16

# Salmon index (combine transcripts.fa + decoys):
grep "^>" resources/mouse/GRCm39.primary_assembly.genome.fa | cut -d ' ' -f1 | sed 's/^>//' > resources/mouse/decoys.txt
cat resources/mouse/gencode.vM34.transcripts.fa resources/mouse/GRCm39.primary_assembly.genome.fa > resources/mouse/gentrome.fa
salmon index -t resources/mouse/gentrome.fa -d resources/mouse/decoys.txt -i resources/mouse/salmon_index -k 31 -p 16

# BED12 for RSeQC (from GTF):
gtfToGenePred resources/mouse/gencode.vM34.primary_assembly.annotation.gtf /tmp/m.gp
genePredToBed /tmp/m.gp resources/mouse/gencode.vM34.annotation.bed12

# refFlat for Picard CollectRnaSeqMetrics:
gtfToGenePred -genePredExt resources/mouse/gencode.vM34.primary_assembly.annotation.gtf /tmp/m.refflat
awk '{print $12"\t"$0}' /tmp/m.refflat | cut -f1-11 > resources/mouse/gencode.vM34.refFlat.txt

# tx2gene for tximport:
awk '$3 == "transcript"' resources/mouse/gencode.vM34.primary_assembly.annotation.gtf | \
  sed 's/.*transcript_id "\([^"]*\)".*gene_id "\([^"]*\)".*/\1\t\2/' > resources/mouse/tx2gene_mouse.tsv
```

Update `config/species.yaml` with these paths.

## 2. Fill the sample sheet

Edit `config/samples.tsv`. Add one row per sample. Required columns:
`sample_id`, `fastq_r1`, `fastq_r2`. Add any metadata columns you want to use
in the design (`condition`, `batch`, `timepoint`, `sex`, ...).

## 3. Choose your design and comparisons

Edit `config/config.yaml`:
- `species:` — `human` | `mouse` | `rat`
- `de.design_formula:` — e.g. `"~ batch + condition"`
- `de.reference_level:` — the level treated as denominator
- `de.batch_column:` — column to inspect in QC plots
- `de.comparisons:` — list of `{name, factor, numerator, denominator}`
- `enrichment.gene_id_type:` — `ENSEMBL` for `featurecounts.attribute: gene_id`, `SYMBOL` for `gene_name`

## 4. Install + run

```bash
bash setup_env.sh
mamba activate oracle-rnaseq

snakemake -s workflow/Snakefile -n --configfile config/config.yaml          # dry run
snakemake -s workflow/Snakefile --cores 32 --configfile config/config.yaml --use-conda
```

Outputs:
- `results/multiqc/multiqc_report.html` — aggregate QC
- `results/r_outputs/*.csv` — DE tables, enrichment, summary
- `results/r_outputs/Volcano_*.png`, `Heatmap_*.png`, `QC_*.png`, etc.
- `results/stringtie/gffcompare.*` — novel transcript annotation summary
- `results/r_outputs/sessionInfo.txt` — reproducibility log
