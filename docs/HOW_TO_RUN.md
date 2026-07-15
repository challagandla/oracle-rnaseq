# How to run ORACLE RNA-seq

This is the concise command guide for experienced users. The workflow supports
**paired-end bulk RNA-seq only**. New users and anyone designing a new comparison
should follow the [complete tutorial](../TUTORIAL.md).

## 1. Install and verify

```bash
bash setup.sh
bash setup.sh --check
```

No Conda activation is required.

## 2. Prepare one matching reference

The template configuration defaults to human:

```bash
bash prepare_references.sh human
```

Supported alternatives are `mouse` and `rat`. Select the same species in
`config/config.yaml`. The helper builds the STAR and Salmon indexes and the
annotation resources defined by `config/species.yaml`.

## 3. Prepare the project inputs

Replace every template row in `config/samples.tsv`. Required columns are:

```text
sample_id    fastq_r1    fastq_r2
```

Add every variable used by the model. Then review `config/config.yaml`, especially:

- `species`;
- `de.design_formula`;
- `de.primary_factor`;
- `de.continuous_covariates`;
- `de.reference_level`;
- `de.comparisons`;
- `de.use_salmon` and `de.use_sva`;
- `featurecounts.attribute` and `enrichment.gene_id_type`; and
- `strandedness`.

`de.batch_column` labels QC plots; it adjusts the model only if the same batch
variable is included in `de.design_formula`.

## 4. Preflight, run, and resume

```bash
bash run.sh --dry-run
bash run.sh --cores 16
bash run.sh --cores 16 --rerun-incomplete
```

The Snakemake preflight validates paired FASTQs, references, sample metadata,
comparison levels, continuous covariates, replicate structure, and reference
level. Before fitting DESeq2, the R stage also validates every modeled variable,
design rank, and residual degrees of freedom. Correct failures instead of
bypassing them.

Use a project-specific configuration with:

```bash
bash run.sh --cores 16 --configfile path/to/project-config.yaml
```

## 5. Optional FastQ Screen

FastQ Screen is default-off. Build its large reference panel, enable it in the
configuration, and run it with:

```bash
bash run.sh --cores 8 fastq_screen_genomes
# Set fastq_screen.enabled: true in the selected config.
bash run.sh --cores 8 contamination
```

It can flag unexpected genome-panel matches but cannot detect ordinary
within-species sample swaps.

## 6. Useful targets

```bash
bash run.sh --cores 8 qc_raw
bash run.sh --cores 8 contamination
bash run.sh --cores 16 align_star
bash run.sh --cores 16 quant
bash run.sh --cores 16 novel_transcripts
bash run.sh --cores 8 export_for_r
bash run.sh --cores 4 run_r
bash run.sh --cores 8 multiqc
```

`export_for_r` requires and materializes:

- `results/r_inputs/counts.tsv`;
- `results/r_inputs/metadata.tsv`;
- `results/r_inputs/tx2gene.tsv`; and
- `results/r_inputs/resolved_config.yaml`.

`run_r` requires only the R completion target and does not force bigWigs. When
`de.use_salmon: true`, the DE rule also requires every sample's `quant.sf` and
stops if Salmon inputs are incomplete.

## 7. Review before interpreting

Start with:

- `results/multiqc/multiqc_report.html`;
- `results/qc/strandedness.tsv`;
- the underlying raw and post-alignment QC reports; and
- the PCA, sample-distance, dispersion, and Cook's-distance outputs.

Use QC as evidence. Do not exclude a sample automatically from one universal
threshold.

Confirm the exact statistical analysis from:

- `results/r_inputs/resolved_config.yaml`;
- `results/r_outputs/design_matrix.tsv`;
- `results/r_outputs/metadata_used.tsv`;
- `results/r_outputs/results_names.txt`;
- `results/r_outputs/count_source.txt`;
- `results/r_outputs/sessionInfo.txt`; and
- `results/r_outputs/analysis_summary.csv`.

The R rule log captures both standard output and errors.

Each `DE_<comparison>.csv` contains the complete gene result. The adjusted
p-value controls multiple testing; the configured fold-change cutoff is a
separate effect-size screen, not a different null hypothesis. Only heatmap
display is capped. GO/KEGG use the tested-gene universe, and GSEA ranks the signed
Wald statistic by default.

Salmon/tximport and featureCounts both feed gene-level DE. StringTie is an
exploratory assembly branch. Neither provides transcript-level DE or differential
transcript usage in this workflow.
