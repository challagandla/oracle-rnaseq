# ORACLE RNA-seq best-practice checklist

Use this checklist with the [complete tutorial](../TUTORIAL.md). It emphasizes
evidence and documented decisions rather than universal automatic thresholds.

## Experimental design

- [ ] Define the independent biological unit before creating sample IDs.
- [ ] Do not count technical resequencing or repeated measurement of one library
      as independent biological replication.
- [ ] Use a study-specific power calculation where possible; no fixed replicate
      number guarantees adequate power.
- [ ] Balance and randomize condition across known technical batches.
- [ ] Record condition, batch, donor/block, and relevant biological covariates in
      the sample sheet before examining DE results.
- [ ] Avoid perfect confounding, such as all controls in one batch and all treated
      samples in another.
- [ ] Prespecify comparison factor, numerator, denominator, and interpretation.

## Inputs and references

- [ ] Confirm that every library has paired R1 and R2 FASTQs. Single-end data are
      not supported by this workflow.
- [ ] Use unique, simple sample IDs and verify that metadata rows match FASTQ
      pairs exactly.
- [ ] Use one compatible genome assembly and annotation release across FASTA,
      GTF, STAR, Salmon, BED, chromosome-size, and tx2gene resources.
- [ ] Keep raw data, downloaded references, private project metadata, and results
      outside version control.
- [ ] Run `bash setup.sh --check` and `bash run.sh --dry-run` before processing.

## Statistical design

- [ ] Include every adjustment variable in `de.design_formula`; setting
      `de.batch_column` alone only labels QC plots.
- [ ] Set `de.primary_factor` to the main categorical factor used for the
      reference level, default contrasts, and replicate checks.
- [ ] Declare genuinely continuous modeled variables in
      `de.continuous_covariates`.
- [ ] Keep numeric-looking categories categorical unless a linear per-unit effect
      is scientifically intended.
- [ ] Check reference, numerator, and denominator direction before running.
- [ ] Treat a rank-deficient design as a scientific-identifiability problem, not
      a software nuisance.
- [ ] Use donor/block terms only when they represent real repeated or matched
      measurements.
- [ ] Use interactions only when their coefficient and contrast interpretation
      answer a prespecified biological question.
- [ ] Request SVA only when latent technical structure is plausible and the
      augmented model is supportable; do not use it to conceal confounding.

## Read and contamination QC

- [ ] Compare FastQC and fastp before/after results across all samples.
- [ ] Investigate unusual read loss, base-quality, GC, duplication, or
      overrepresented-sequence patterns in the context of library chemistry.
- [ ] If FastQ Screen is enabled, interpret target-species and unexpected-panel
      matches together with laboratory history.
- [ ] Do not describe FastQ Screen as a within-species donor or sample-swap test.
- [ ] Avoid automatic exclusion from one fixed read-level threshold.

## Alignment, strand, and library QC

- [ ] Review STAR unique, multimapping, and unmapped categories across comparable
      samples rather than relying on one universal mapping cutoff.
- [ ] Investigate assembly/annotation mismatch when splice or assignment metrics
      are unexpectedly poor.
- [ ] Inspect both RSeQC orientation fractions and the confidence/status of each
      inferred strandedness call.
- [ ] Resolve ambiguous automatic strand calls from protocol and raw evidence;
      never allow them to default silently.
- [ ] Interpret duplicate metrics together with expression concentration and
      preseq complexity; high RNA-seq duplication can be biological or technical.
- [ ] Review gene-body coverage, read distribution, Picard RNA metrics, Qualimap,
      flagstat, and browser tracks as complementary evidence.
- [ ] Confirm featureCounts assignment is compatible with the resolved strand and
      annotation. Paired fragments should require both mates and exclude
      chimeric pairs (`-B -C`).
- [ ] Do not remove a sample automatically because one QC metric is unusual.

## Sample-level statistical QC

- [ ] Review library sizes, normalized-count distributions, sample distances,
      PCA, dispersion, and Cook's diagnostics before reading volcano plots.
- [ ] Compare clustering with condition, batch, donor, and other recorded
      metadata.
- [ ] Investigate sample-sheet mistakes, FASTQ swaps, contamination, or missing
      covariates before considering exclusion.
- [ ] Base exclusions on multiple evidence sources and document the rationale.
- [ ] After a justified exclusion, rerun from a recorded sample sheet and compare
      conclusions with the original analysis where appropriate.

## Differential expression

- [ ] Confirm `resolved_config.yaml`, `design_matrix.tsv`, `metadata_used.tsv`,
      `results_names.txt`, and `count_source.txt` match the intended analysis.
- [ ] Use adjusted p-values for multiple-testing control.
- [ ] Treat the configured absolute fold-change cutoff as a separate biological
      effect-size screen, not as the DESeq2 null hypothesis.
- [ ] Report comparison direction, shrunken effect size, uncertainty, adjusted
      p-value, and expression/QC context together.
- [ ] Require the configured shrinkage method to succeed; never silently label
      unshrunk estimates as shrunken.
- [ ] Keep the full DEG set in tables, summaries, and enrichment. Limit only the
      heatmap display when necessary for readability.
- [ ] Do not equate statistical significance with biological importance or lack
      of significance with proof of no effect.

## Salmon and StringTie

- [ ] Verify `count_source.txt` before comparing or reporting analyses.
- [ ] When Salmon is selected, require complete `quant.sf` files and a compatible
      tx2gene map; do not silently fall back to featureCounts.
- [ ] Preserve tximport length/offset information through
      `DESeqDataSetFromTximport` for Salmon-derived gene-level DE.
- [ ] Describe the implemented Salmon route as gene-level DE, not transcript-level
      DE or differential transcript usage.
- [ ] Treat strand-aware StringTie/gffcompare results as exploratory transcript
      annotations requiring suitable validation.

## Enrichment

- [ ] Match `featurecounts.attribute` to `enrichment.gene_id_type` and inspect ID
      mapping losses.
- [ ] Use filtered/tested, successfully mappable genes as the GO/KEGG universe.
- [ ] Interpret over-representation analysis in relation to the DEG/effect-size
      screen and examine up/down directions separately when useful.
- [ ] Interpret default GSEA ranking as the signed Wald statistic; confirm what
      positive and negative directions mean for the configured comparison.
- [ ] Review adjusted significance, normalized enrichment score, leading-edge
      genes, set size, and redundant terms.
- [ ] Do not claim that enrichment alone proves pathway activation or causality.

## Reproducibility and archival

- [ ] Preserve the code version, sample sheet, reference releases, environment
      YAML specifications, and R rule log.
- [ ] Preserve `results/r_inputs/resolved_config.yaml`.
- [ ] Preserve `results/r_outputs/design_matrix.tsv`, `metadata_used.tsv`,
      `results_names.txt`, `count_source.txt`, `analysis_summary.csv`, and
      `sessionInfo.txt`.
- [ ] Record that environment YAMLs are compatible software specifications, not
      exact cross-platform lockfiles.
- [ ] Use a new results directory or preserve the prior result set for materially
      changed analyses.
- [ ] Document why samples, covariates, count source, comparisons, thresholds, or
      enrichment settings changed between runs.
