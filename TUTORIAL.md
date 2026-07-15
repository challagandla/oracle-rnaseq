# ORACLE RNA-seq: Beginner-to-Advanced Tutorial

This tutorial takes a paired-end bulk RNA-seq project from experimental design
through final interpretation. It explains what each stage does, why it matters,
what evidence to inspect, and where the workflow deliberately stops.

The most important principle is simple: a successful command is not the same as
a trustworthy biological result. Software checks establish that the workflow ran;
quality-control and design checks establish whether its estimates are meaningful.

## Contents

1. [What this workflow answers](#1-what-this-workflow-answers)
2. [Design the experiment before running software](#2-design-the-experiment-before-running-software)
3. [Understand the workflow](#3-understand-the-workflow)
4. [Install the software](#4-install-the-software)
5. [Prepare a reference](#5-prepare-a-reference)
6. [Prepare FASTQs and the sample sheet](#6-prepare-fastqs-and-the-sample-sheet)
7. [Configure the statistical design](#7-configure-the-statistical-design)
8. [Run the strict preflight](#8-run-the-strict-preflight)
9. [Optional contamination screening](#9-optional-contamination-screening)
10. [Run and resume the workflow](#10-run-and-resume-the-workflow)
11. [What each stage does](#11-what-each-stage-does)
12. [Use QC as an evidence gate](#12-use-qc-as-an-evidence-gate)
13. [Understand the output and provenance](#13-understand-the-output-and-provenance)
14. [Interpret differential expression](#14-interpret-differential-expression)
15. [Interpret enrichment](#15-interpret-enrichment)
16. [Advanced designs and count sources](#16-advanced-designs-and-count-sources)
17. [Reproducibility and rerunning](#17-reproducibility-and-rerunning)
18. [Troubleshooting](#18-troubleshooting)
19. [Adding another species](#19-adding-another-species)
20. [Completion checklist](#20-completion-checklist)

---

## 1. What this workflow answers

Bulk RNA-seq measures the combined RNA abundance in a population of cells. A
typical differential-expression question is:

> After accounting for the variables in the experimental design, which genes
> differ between the numerator and denominator groups, and how large are those
> differences?

ORACLE turns paired-end FASTQ files into:

- read, alignment, library, and sample-level QC;
- gene-level counts;
- optional Salmon-derived gene-level counts through tximport;
- DESeq2 estimates for configured comparisons;
- GO/KEGG over-representation analysis and preranked GSEA;
- normalized coverage tracks; and
- exploratory StringTie transcript assemblies.

### Supported scope

The implemented workflow supports **paired-end bulk RNA-seq only**. It does not
currently support:

- single-end libraries;
- single-cell or spatial RNA-seq;
- transcript-level differential expression;
- differential transcript usage;
- fusion calling as a validated endpoint; or
- within-species donor/sample identity verification.

Salmon estimates transcript abundance, but the implemented statistical route
summarizes those estimates to genes. StringTie and gffcompare describe candidate
assemblies; they do not provide a replicated transcript-level DE test.

### What the workflow cannot repair

No statistical method can fully rescue a design in which biological condition is
perfectly confounded with batch. Likewise, more sequencing depth cannot replace
independent biological replication. Resolve these problems before sequencing or,
if the data already exist, state the limitation rather than hiding it in a model.

---

## 2. Design the experiment before running software

### Identify the experimental unit

The experimental unit is the independent entity to which the condition was
applied: for example, a patient, animal, culture, or independently treated well.
Repeated sequencing of the same library is technical replication, not an
additional biological replicate.

Record one sample-sheet row per library. If multiple libraries represent the same
donor or experimental unit, include a `donor` or equivalent column and choose a
model appropriate for that dependence. Do not relabel technical repeats as
independent samples to increase the apparent sample size.

### Replication and power

There is no universal replicate count that guarantees adequate power. Power
depends on biological variability, effect size, sequencing depth, balance,
multiple testing, and the model. More independent biological replicates are
usually more valuable than deeper sequencing once gene-level counts are stable.
Use a study-specific power analysis where possible and treat very small groups as
exploratory.

The workflow requires at least two samples in each numerator and denominator
level and warns when either has fewer than three. That is a structural minimum,
not a claim of adequate power; many studies need more biological replicates.

### Balance, randomization, and confounding

- Distribute conditions across extraction dates, library-preparation batches,
  sequencing lanes, operators, and other technical factors.
- Randomize processing order where practical.
- Record known technical and biological variables before looking at DE results.
- Avoid a design in which every case is in one batch and every control is in
  another; the condition effect cannot then be separated from batch.
- Keep group sizes reasonably balanced unless the scientific design requires
  otherwise.

### Decide comparisons in advance

Write down the numerator, denominator, factor, and expected interpretation before
running the workflow. For `treated_vs_control`, a positive log2 fold-change means
higher expression in treated samples when treated is the numerator and control is
the denominator.

### Plan QC decisions before seeing the result

Decide which evidence would trigger investigation, reprocessing, or exclusion.
Avoid universal automatic thresholds: acceptable duplication, mapping, rRNA, and
gene-body profiles depend on organism, tissue, library chemistry, read length,
reference completeness, and study purpose. A sample should not be excluded only
because one metric looks unusual. Investigate concordant evidence and document
the decision.

---

## 3. Understand the workflow

```text
paired-end FASTQ
   |
   | 01  FastQC + fastp                 read QC and adapter/quality trimming
   | 01b FastQ Screen, optional         genome-panel screening; default off
   v
trimmed paired FASTQ
   |
   | 02  STAR two-pass                  splice-aware alignment
   v
coordinate-sorted BAM
   |
   | 03  duplicate marking + RSeQC + Picard + Qualimap + preseq + flagstat
   |     confidence-aware strandedness inference
   |
   |-- 04 featureCounts                 paired-fragment gene counts
   |-- 05 Salmon                        transcript estimates; optional gene-count source
   |-- 06 StringTie + gffcompare        strand-aware exploratory assembly
   |-- 07 export_for_r                  counts, metadata, tx2gene, resolved config
   |-- 08 MultiQC                       aggregate technical QC
   `-- 09 DESeq2 + shrinkage + enrichment
```

The full default target also produces normalized bigWig coverage tracks. The
`run_r` target runs only the statistical stage from prepared R inputs; it does
not force bigWig generation.

### Built-in fail-closed behavior

The workflow stops instead of silently guessing when:

- required sample, FASTQ, reference, design, or comparison information is
  invalid;
- the design matrix is not full rank;
- reference levels or comparison levels are absent;
- automatic strandedness is ambiguous;
- Salmon is selected for DE but its required quantification inputs are missing;
- requested SVA cannot be estimated validly; or
- configured effect-size shrinkage fails.

These errors protect the interpretation. Fix the cause or make an explicit,
scientifically justified configuration choice; do not bypass the check merely to
finish the run.

---

## 4. Install the software

Use Linux or WSL. Reference indexing for a mammalian genome commonly needs tens
of gigabytes of RAM and substantial free disk space. Package installation is much
smaller than a complete reference plus a real dataset, but exact requirements
depend on the platform and Conda cache.

```bash
git clone https://github.com/challagandla/oracle-rna-seq.git
cd oracle-rna-seq
bash setup.sh
```

`setup.sh` uses an existing Conda installation or installs a checksum-verified
Miniforge release without editing shell startup files. It creates the
`oracle-rna-runner` environment, creates all 17 rule environments, and runs tool
or import smoke checks.

Verify the installation:

```bash
bash setup.sh --check
bash run.sh --help
```

Useful installation modes:

```bash
bash setup.sh --runner-only   # create rule environments when first needed
bash setup.sh --help
```

No `conda activate` command is required. `run.sh` locates the runner and clears
personal R/Python library overrides before starting Snakemake. The environment
YAML files specify compatible software versions; they are not exact
platform-specific lockfiles.

If installation is interrupted, rerun `bash setup.sh`. Completed environments
are reused and incomplete ones are rebuilt or updated.

---

## 5. Prepare a reference

The checked-in configuration defaults to human:

```bash
bash prepare_references.sh human
```

Other supported choices are:

```bash
bash prepare_references.sh mouse
bash prepare_references.sh rat
THREADS=16 bash prepare_references.sh human
```

The helper creates the selected species directory under `resources/` and prepares:

- genome FASTA and index;
- gene annotation GTF;
- transcript FASTA;
- STAR index;
- decoy-aware Salmon index;
- chromosome sizes;
- BED12 annotation for RSeQC;
- transcript-to-gene mapping; and
- an RSeQC gene-body reference.

The workflow builds the Picard refFlat file when needed. Paths are declared in
`config/species.yaml`.

If reference preparation is interrupted, rerun the same command. Downloads are
resumed, compressed files are integrity-checked, and generated indexes or lifted
BED files replace their final paths only after successful completion.

### Reference consistency gate

Before continuing, confirm that:

- `config/config.yaml` selects the species you prepared;
- FASTA, GTF, STAR index, Salmon index, BED12, and tx2gene all represent the same
  assembly/annotation release;
- chromosome naming is compatible across FASTA, GTF, and BED files; and
- enough disk remains for FASTQs, BAMs, trimmed reads, Conda environments, and
  results.

Mixing assemblies or annotation releases can produce plausible-looking but wrong
or incomplete results.

---

## 6. Prepare FASTQs and the sample sheet

Place paired FASTQs under ignored `data/fastq/` or use absolute paths. Each
library must have an R1 and R2 file.

Edit `config/samples.tsv`. It is tab-separated and must include:

```text
sample_id    fastq_r1    fastq_r2
```

Add every variable needed by the model or QC. Example:

```tsv
sample_id	condition	batch	donor	age	fastq_r1	fastq_r2
Ctrl_D01	control	A	D01	43	data/fastq/Ctrl_D01_R1.fastq.gz	data/fastq/Ctrl_D01_R2.fastq.gz
Ctrl_D02	control	B	D02	51	data/fastq/Ctrl_D02_R1.fastq.gz	data/fastq/Ctrl_D02_R2.fastq.gz
Ctrl_D03	control	A	D03	38	data/fastq/Ctrl_D03_R1.fastq.gz	data/fastq/Ctrl_D03_R2.fastq.gz
Trt_D04	treated	B	D04	49	data/fastq/Trt_D04_R1.fastq.gz	data/fastq/Trt_D04_R2.fastq.gz
Trt_D05	treated	A	D05	46	data/fastq/Trt_D05_R1.fastq.gz	data/fastq/Trt_D05_R2.fastq.gz
Trt_D06	treated	B	D06	54	data/fastq/Trt_D06_R1.fastq.gz	data/fastq/Trt_D06_R2.fastq.gz
```

Use simple, unique sample IDs. The preflight validates IDs, required columns,
FASTQ existence, paired inputs, missing metadata, and design compatibility.

### Categorical versus continuous metadata

Values such as `condition`, `batch`, `sex`, and `donor` are normally categorical,
even if someone encoded their levels as `0` and `1`. Variables such as age or a
measured dose may be continuous. Continuous covariates must be declared
explicitly in the configuration; all other modeled variables are treated as
categorical. This prevents numeric-looking group labels from silently becoming a
linear covariate.

### Paired or blocked experiments

For measurements from the same donor under multiple conditions, use the same
donor label in both rows and include donor in the design, for example:

```yaml
de:
  design_formula: "~ donor + condition"
  primary_factor: "condition"
```

Do not use this formula for unrelated samples merely because the sample counts
are equal. The blocking column must represent a real dependence in the design.

---

## 7. Configure the statistical design

Edit `config/config.yaml`. A basic two-group design is:

```yaml
species: "human"

de:
  design_formula: "~ condition"
  primary_factor: "condition"
  continuous_covariates: []
  reference_level: "control"
  batch_column: "batch"
  use_sva: false
  use_salmon: false
  comparisons:
    - name: "treated_vs_control"
      factor: "condition"
      numerator: "treated"
      denominator: "control"
  padj_cutoff: 0.05
  lfc_cutoff: 1.0
  shrink_method: "ashr"

featurecounts:
  attribute: "gene_id"

enrichment:
  gene_id_type: "ENSEMBL"

strandedness: "auto"
```

### Design formula

The formula tells DESeq2 which variables to model. Examples:

```yaml
design_formula: "~ condition"
design_formula: "~ batch + condition"
design_formula: "~ donor + condition"
design_formula: "~ age + batch + condition"
```

Place the main condition of interest after nuisance covariates for clarity. The
configured comparison still defines the exact numerator and denominator.

`primary_factor` names the main categorical factor. The workflow uses it to
validate and set `reference_level`, to determine the default comparison factor,
and to evaluate replicate structure. It must be a sample-sheet column and must
not be listed as a continuous covariate.

`batch_column` is used for visualization and QC labeling. It does **not** adjust
the DE model by itself. To estimate a condition effect adjusted for batch, include
`batch` in `design_formula`.

### Continuous covariates

Declare every genuinely continuous modeled variable:

```yaml
de:
  design_formula: "~ age + condition"
  continuous_covariates: ["age"]
```

The model then estimates a linear change per unit of age. Inspect the variable's
range and consider whether a linear relationship is scientifically reasonable.
Do not declare categorical codes as continuous.

### Reference and comparison direction

The preflight verifies that the reference, numerator, and denominator levels
exist. For:

```yaml
name: "treated_vs_control"
factor: "condition"
numerator: "treated"
denominator: "control"
```

a positive fold-change means higher expression in treated samples. Use names
that preserve this direction unambiguously; validated names are recorded in the
output provenance.

### Identifier consistency

The count key and enrichment input type must agree:

- `featurecounts.attribute: gene_id` normally pairs with
  `enrichment.gene_id_type: ENSEMBL`;
- `featurecounts.attribute: gene_name` normally pairs with
  `enrichment.gene_id_type: SYMBOL`.

An ID mismatch can make enrichment appear empty even when DE succeeded.

### Strandedness

`strandedness: auto` runs RSeQC and records the two orientation fractions, the
call, and confidence/status for each sample. An ambiguous call stops automatic
processing. Inspect the library protocol and raw RSeQC result, then set an
explicit `unstranded`, `forward`, or `reverse` override only when justified.

### FeatureCounts safeguards

The paired-end count rule requires both mates to be aligned (`-B`) and excludes
fragments whose mates map to different chromosomes (`-C`). It also uses the
validated strand setting. These choices make the gene count matrix a
paired-fragment measurement rather than a mixture of incomplete or chimeric
pairs.

---

## 8. Run the strict preflight

First verify the installation:

```bash
bash setup.sh --check
```

Then ask Snakemake to resolve the complete workflow without processing reads:

```bash
bash run.sh --dry-run
```

The Snakemake preflight checks the sample sheet, FASTQ pairs, species resources,
continuous-covariate declarations, comparison levels, reference level, and
replicate structure. Before fitting DESeq2, the R stage revalidates every modeled
variable and requires a full-rank design with residual degrees of freedom. Correct
these errors rather than bypassing them.

### Why full-rank validation matters

A rank-deficient design contains effects that cannot be estimated separately.
The common example is perfect batch-condition confounding. Removing a variable
only to make the error disappear changes the scientific question; do so only if
the revised model is defensible.

### Resolved configuration

The workflow materializes the fully resolved settings as:

```text
results/r_inputs/resolved_config.yaml
```

This is the exact configuration handed to R, including defaults and command-line
overrides. It prevents the statistical stage from silently rereading a different
configuration later. `export_for_r` requires this file together with
`counts.tsv`, `metadata.tsv`, and `tx2gene.tsv`.

---

## 9. Optional contamination screening

FastQ Screen is disabled by default because its reference panel is large and is
not part of the repository.

Build the panel once:

```bash
bash run.sh --cores 8 fastq_screen_genomes
```

Then enable it in `config/config.yaml`:

```yaml
fastq_screen:
  enabled: true
```

Run only that stage or include it in the full workflow:

```bash
bash run.sh --cores 8 contamination
bash run.sh --cores 16
```

FastQ Screen maps a read subset against a panel of genomes and common sequence
sources. It can support investigation of unexpected species, rRNA, vectors,
PhiX, adapters, or other configured references. Interpret the pattern relative
to the expected organism and library chemistry.

It cannot prove sample identity within one species. For example, reads that look
human do not show which human donor supplied them. Use genotype-based identity
or fingerprinting methods when sample-swap detection is required.

---

## 10. Run and resume the workflow

Run the complete workflow:

```bash
bash run.sh --cores 16
```

Resume after correcting an interrupted or failed job:

```bash
bash run.sh --cores 16 --rerun-incomplete
```

Useful targets:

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

`export_for_r` prepares all four statistical inputs: counts, metadata, tx2gene,
and the resolved configuration. `run_r` requires only the R completion target
and does not force bigWig creation. If `de.use_salmon: true`, the DE rule also
requires each configured sample's `quant.sf`; missing Salmon inputs stop the run.

Use a project-specific configuration without changing the template:

```bash
bash run.sh --cores 16 --configfile path/to/project-config.yaml
```

Snakemake tracks inputs, outputs, parameters, and incomplete jobs. Do not delete
metadata or touch output timestamps simply to force completion. Use the dry run
to understand what will be rebuilt.

---

## 11. What each stage does

### 01 — Raw-read QC and trimming

FastQC profiles base quality, adapter sequence, duplication, GC distribution,
overrepresented sequence, and other read-level features. fastp trims configured
adapters and low-quality sequence and writes before/after summaries.

Interpret changes in context. A large loss of sequence is evidence to investigate
adapter settings, read quality, or library construction; it is not by itself an
automatic exclusion rule.

### 01b — Optional FastQ Screen

Raw reads are screened against the configured panel. Results are included in
MultiQC when enabled. This stage is a contamination clue, not a donor-identity
test.

### 02 — STAR two-pass alignment

STAR aligns spliced reads to the selected genome. Two-pass mode uses junctions
found in the first pass to improve the second pass. Outputs include the
coordinate-sorted BAM, splice-junction table, alignment summary, and configured
chimeric-read output.

Review unique and multimapping fractions, unmapped categories, splice junctions,
and consistency across samples. An unusual value is a reason to investigate
reference choice, contamination, read quality, or biology—not a universal reason
to remove the sample.

### 03 — Post-alignment QC and strand inference

This stage provides complementary evidence:

- Picard duplicate metrics and RNA-seq metrics;
- RSeQC orientation fractions, gene-body coverage, and read distribution;
- Qualimap RNA-seq summaries;
- preseq library-complexity estimates;
- samtools flagstat; and
- normalized bigWig tracks.

Duplicate marking preserves reads for RNA-seq QC; duplicates are not blindly
removed because abundant transcripts can produce legitimate repeated fragments.

Automatic strand inference records its evidence and confidence. Ambiguous calls
fail rather than silently defaulting to unstranded. StringTie, featureCounts, and
Picard receive the resolved orientation.

### 04 — featureCounts

featureCounts assigns paired fragments to annotated features. The rule uses the
resolved strand, requires both mates (`-B`), excludes chimeric pairs (`-C`), and
honors the configured feature type and identifier attribute.

Review the assignment summary. A low assigned fraction can reflect wrong
strandedness, incompatible annotation, non-gene RNA, contamination, or poor
alignment. Diagnose the cause before changing parameters.

### 05 — Salmon

Salmon estimates transcript abundance with sequence and GC-bias correction. The
workflow can import these estimates with tximport and construct a
`DESeqDataSetFromTximport`, preserving its length/offset information for
gene-level DE.

Setting `de.use_salmon: true` is fail-closed: missing quantifications or mapping
inputs stop the analysis. It never silently switches back to featureCounts.
This route still produces **gene-level** differential expression. It does not
implement transcript-level DE or differential transcript usage.

### 06 — StringTie and gffcompare

StringTie assembles transcripts per sample using the resolved library strand,
merges assemblies, and compares the result with the reference using gffcompare.
These outputs help describe candidate known and novel structures.

Assembly evidence is sensitive to coverage, alignment, annotation, and filtering.
Do not treat a gffcompare class code as replicated differential-expression
evidence. Validate important novel transcripts with suitable orthogonal evidence.

### 07 — Export for R

This stage writes:

- `results/r_inputs/counts.tsv`;
- `results/r_inputs/metadata.tsv`;
- `results/r_inputs/tx2gene.tsv`; and
- `results/r_inputs/resolved_config.yaml`.

These files form a frozen interface between workflow processing and statistical
analysis.

### 08 — MultiQC

MultiQC aggregates the technical reports into
`results/multiqc/multiqc_report.html`. Use it to compare samples and discover
coherent patterns across tools. Always inspect the underlying report when an
aggregate plot hides detail.

### 09 — DESeq2 and enrichment

The R stage revalidates the design, chooses the requested count source, constructs
the correct DESeq2 object, filters low-information genes, estimates size factors
and dispersion, fits the model, applies required effect-size shrinkage, writes
complete DE tables, and performs enrichment.

The complete set of genes passing the statistical filters is retained in each DE
table and DEG set. Only the heatmap display is capped to keep the figure readable;
that display cap does not truncate tables, summaries, or enrichment inputs.

---

## 12. Use QC as an evidence gate

Review QC before interpreting DE. A useful order is:

### Gate 1 — Input and trimming evidence

- Are read counts and read lengths plausible for the intended libraries?
- Are adapter and low-quality patterns improved after trimming?
- Are R1 and R2 behavior consistent?
- Does one sample differ sharply from the rest, and is there a technical reason?

### Gate 2 — Contamination evidence

If FastQ Screen was enabled, does each sample primarily match the expected
organism? Are unexpected rRNA, vector, PhiX, or other panel signals coherent with
the library and laboratory history? Remember that this does not test donor
identity within a species.

### Gate 3 — Alignment and annotation evidence

- Are unique/multimapping and unmapped categories consistent across comparable
  samples?
- Are splice-junction and gene-assignment patterns compatible with the assay?
- Could an assembly/annotation mismatch explain the result?

### Gate 4 — Library structure

- Is strand inference confident and consistent with the protocol?
- Do gene-body coverage and RNA-seq metrics suggest degradation or strong bias?
- Do duplication and preseq together suggest limited complexity?
- Are read distributions plausible for the library selection method?

### Gate 5 — Sample-level statistical QC

- Do library sizes and normalized-count distributions look coherent?
- Does sample-distance clustering match the experimental structure?
- Does PCA reveal condition, batch, donor, or an unexpected axis?
- Do Cook's-distance diagnostics identify samples or genes requiring review?

### Decide, document, rerun

Do not exclude a sample automatically from a single fixed threshold. Combine
evidence across raw reads, alignment, library metrics, metadata, and sample-level
plots. Check for sample-sheet or FASTQ mistakes first. If exclusion is justified,
record the evidence and scientific rationale, update the sample sheet, rerun from
the documented configuration, and compare conclusions with the original analysis
where appropriate.

---

## 13. Understand the output and provenance

Major output directories are:

```text
results/
|-- trimmed/                         trimmed paired FASTQs
|-- bam/                             STAR and duplicate-marked BAMs
|-- counts/                          per-sample featureCounts outputs
|-- salmon/<sample>/                 quant.sf and Salmon metadata
|-- stringtie/                       assemblies and gffcompare outputs
|-- tracks/                          normalized bigWig files
|-- qc/                              raw/post-alignment QC and strand evidence
|-- multiqc/multiqc_report.html
|-- r_inputs/
|   |-- counts.tsv
|   |-- metadata.tsv
|   |-- tx2gene.tsv
|   `-- resolved_config.yaml
`-- r_outputs/
    |-- DE_<comparison>.csv
    |-- normalised_counts.csv
    |-- analysis_summary.csv
    |-- design_matrix.tsv
    |-- metadata_used.tsv
    |-- results_names.txt
    |-- count_source.txt
    |-- sessionInfo.txt
    |-- Volcano_*.png, MA_*.png, Heatmap_*.png
    |-- QC_*.png and QC_*.csv
    `-- *_GO_*.csv, *_KEGG.csv, *_GSEA_*.csv
```

### Provenance files

- `resolved_config.yaml` is the exact resolved configuration passed to R.
- `design_matrix.tsv` records the actual model matrix used for fitting.
- `metadata_used.tsv` records metadata after validation and ordering.
- `results_names.txt` records the DESeq2 coefficient/result names.
- `count_source.txt` records whether featureCounts or Salmon/tximport supplied
  the gene-level counts.
- `sessionInfo.txt` records the R version and loaded package versions.
- `analysis_summary.csv` summarizes the configured comparisons.

The R rule log captures both standard output and errors. Keep it with these
provenance files when archiving or sharing an analysis.

### The DE result table

Each `DE_<comparison>.csv` includes the complete per-gene result. Important
columns include:

| Column | Meaning |
|---|---|
| gene identifier | The featureCounts/tximport gene key |
| `baseMean` | Mean normalized abundance across samples |
| `log2FoldChange` | Required shrunken numerator-versus-denominator effect |
| `lfcSE` | Uncertainty associated with the estimated effect |
| `stat` | Signed Wald statistic used for default GSEA ranking |
| `pvalue` | Per-gene Wald-test p-value |
| `padj` | Benjamini-Hochberg adjusted p-value |

Verify the comparison direction before interpreting the sign.

---

## 14. Interpret differential expression

### Start with the design and count source

Before reading a volcano plot, open:

- `resolved_config.yaml`;
- `design_matrix.tsv`;
- `metadata_used.tsv`;
- `results_names.txt`; and
- `count_source.txt`.

Confirm that the intended samples, covariates, reference, comparison direction,
and count source were actually used.

### Normalization is not expression in absolute units

DESeq2 size-factor normalization accounts for library-size/composition differences
under its assumptions. Normalized counts are useful for visualization and
relative comparison, but they are not absolute transcript numbers and should not
be interpreted as cross-gene molecular abundance.

### Dispersion and model fit

Dispersion represents biological and technical variability beyond a simple
Poisson model. Review the dispersion plot, sample distances, PCA, and Cook's
diagnostics together. Unusual samples can have biological explanations; unusual
patterns can also reveal missing covariates, swaps, or technical failures.

### P-value, adjusted p-value, and effect size

The Wald-test null hypothesis concerns the modeled coefficient, generally a zero
log2 fold-change for the requested contrast. `padj` controls the expected false
discovery rate across tested genes under the procedure's assumptions.

The configured `lfc_cutoff` is a separate effect-size screen used to define the
reported DEG set. It does **not** change the null hypothesis into “the effect is
larger than this cutoff.” Therefore report:

- the comparison and direction;
- shrunken log2 fold-change;
- uncertainty and adjusted p-value;
- the chosen effect-size screen; and
- expression and QC context.

A small adjusted p-value can accompany a modest effect, while a large estimated
effect can remain uncertain in a small/noisy study. Neither number should be
interpreted alone.

### Shrinkage

Shrinkage stabilizes noisy log2-fold-change estimates, especially for
low-information genes. The requested shrinkage method must succeed; the workflow
does not silently substitute unshrunk effects. This makes the meaning of the DE
tables and effect-size screens consistent.

### Complete DEG sets versus heatmap display

All genes meeting the adjusted-p-value and effect-size screens are retained for
tables, summaries, and enrichment. A heatmap may show only a configured maximum
number of genes for readability. Never infer the total DEG count from the number
of displayed heatmap rows.

### Batch adjustment

`batch_column` colors or annotates QC plots. It does not adjust the model. Use:

```yaml
de:
  design_formula: "~ batch + condition"
  primary_factor: "condition"
  batch_column: "batch"
```

This estimates the condition coefficient while accounting for the modeled batch
term; it does not erase batch from the raw data. If batch and condition are
perfectly confounded, the strict rank check stops the analysis because separate
effects cannot be identified.

### Continuous covariates

For `~ age + condition`, the age coefficient represents a per-unit linear change
and the condition effect is adjusted for that modeled relationship. Inspect the
range, outliers, and plausibility of linearity. Centering/scaling can help
interpretation, but any transformation should be defined before fitting and
captured in the metadata/configuration.

### Interactions

An interaction asks whether the effect of one variable changes across levels of
another. Interaction coefficients are not equivalent to a simple pairwise
contrast and require careful interpretation. The workflow preserves the original
formula when SVA is used and validates that the resulting model is estimable.
Define interaction comparisons only when the biological question and coefficient
meaning are clear.

### SVA

Surrogate-variable analysis is optional and not a generic repair for poor design.
When `de.use_sva: true`, the workflow preserves the configured formula and fails
if valid surrogate variables cannot be estimated or incorporated. Use SVA only
when latent technical structure is plausible, the sample size supports the
augmented model, and the variables of biological interest are protected. Compare
results and diagnostics with the prespecified base model.

---

## 15. Interpret enrichment

### Over-representation analysis

GO and KEGG over-representation analysis asks whether selected DEGs contain more
members of a term/pathway than expected. The workflow uses the genes that passed
the statistical prefilter and mapped successfully as the tested-gene universe.
This is more appropriate than comparing expressed genes with every gene in the
annotation database.

The result still depends on:

- identifier mapping success;
- DEG and effect-size screens;
- annotation completeness;
- gene-set size and redundancy; and
- the biological composition of the experiment.

Inspect up- and down-regulated enrichment separately when direction matters.

### Preranked GSEA

GSEA uses the full ranked gene list rather than a DEG cutoff. By default, this
workflow ranks genes by the signed Wald statistic, combining direction with
evidence relative to its standard error. This differs from ranking only by
shrunken fold-change, which emphasizes magnitude.

Review normalized enrichment score, direction, adjusted significance, leading
edge genes, and redundancy among related gene sets. A positive score means the
set is concentrated toward the positive end of the configured comparison; first
verify what positive means for the numerator and denominator.

### Responsible pathway claims

Enrichment is a structured summary of the gene-level result. It does not prove
pathway activation, inhibition, direct regulation, or causality. Prefer statements
such as “genes associated with this pathway were enriched” and connect them to
the direction, leading genes, tissue context, and external validation.

---

## 16. Advanced designs and count sources

### FeatureCounts versus Salmon/tximport

The default featureCounts route counts fragments overlapping annotated gene
features. The Salmon route estimates transcript abundance and summarizes it to
genes through tximport while preserving normalization offsets with
`DESeqDataSetFromTximport`.

Choose the route before interpreting results and confirm it in
`count_source.txt`. Do not compare routes as if they are identical measurements;
differences can arise from assignment ambiguity, transcript annotation, effective
length, and bias correction.

Enable Salmon for the DE source with:

```yaml
de:
  use_salmon: true
```

The analysis stops if any required `quant.sf` or tx2gene input is missing. It does
not silently fall back to featureCounts.

### What Salmon does not add here

Although `quant.sf` contains transcript estimates, this workflow's DE result is
gene-level. Transcript-level DE and differential transcript usage require a
separate, explicitly modeled method and are not implemented.

### StringTie interpretation

StringTie uses the resolved strand and produces per-sample and merged candidate
transcripts. gffcompare classifies their relationship to the reference. Treat
novel structures as hypotheses requiring coverage review and, for important
claims, independent validation. The assembly branch is not used as a
transcript-level DE test.

---

## 17. Reproducibility and rerunning

For every reported result, preserve:

- the commit or release used;
- `config/samples.tsv` or the project sample sheet;
- `results/r_inputs/resolved_config.yaml`;
- reference assembly and annotation release;
- the environment YAML specifications;
- the R rule log;
- `design_matrix.tsv`, `metadata_used.tsv`, `results_names.txt`, and
  `count_source.txt`;
- `sessionInfo.txt`; and
- the final QC, DE, and enrichment outputs.

The environment YAMLs constrain software but are not exact cross-platform
lockfiles. For long-term archival, also record the platform and, where required,
create platform-specific explicit package manifests outside the biological
results.

Before rerunning after a configuration change:

1. save the previous resolved configuration and key outputs;
2. run a dry run to inspect the affected jobs;
3. use a new results directory for materially different analyses when practical;
4. keep comparison names stable only when their meaning is unchanged; and
5. document why the analysis changed.

---

## 18. Troubleshooting

### Conda is missing

Run:

```bash
bash setup.sh
```

The installer can create a checksum-verified Miniforge installation without
editing shell startup files.

### Installation was interrupted

Rerun `bash setup.sh`. Then verify with `bash setup.sh --check`.

### Dry run reports missing FASTQs or references

Correct the exact path named in the error. Confirm the selected species and that
the reference resources come from one compatible assembly/annotation release.

### Preflight rejects the design matrix

Look for confounded or duplicate variables, missing levels, single-level factors,
continuous covariates not declared in `continuous_covariates`, or a comparison
that does not match the sample sheet. Do not delete a covariate merely to make the
matrix pass; revise the model only when scientifically justified.

### Automatic strandedness is ambiguous

Inspect the recorded orientation fractions, raw RSeQC output, and library-prep
protocol. If the protocol establishes the correct orientation, set an explicit
override and preserve the reasoning. Do not force the larger fraction when the
evidence is weak.

### FastQ Screen panel is missing

Build it once:

```bash
bash run.sh --cores 8 fastq_screen_genomes
```

Or keep `fastq_screen.enabled: false` if screening is not part of the analysis.

### Salmon was requested but the R stage stops

Confirm every configured sample has a completed `quant.sf`, the tx2gene mapping
exists, and transcript IDs are compatible. The fail-closed behavior is intentional
and prevents an unnoticed switch to featureCounts.

### Enrichment is empty

Check `featurecounts.attribute`, `enrichment.gene_id_type`, mapping success, the
tested-gene universe, and whether any genes meet the configured DE/effect screens.
An empty enrichment result is not necessarily a software failure.

### Reference indexing runs out of RAM

Use a higher-RAM machine or scheduler job and verify available temporary disk.
Small genomes may require a different STAR index parameter, but do not apply a
small-genome setting blindly to a mammalian reference.

### R analysis fails

Read the R rule log, which captures both standard output and errors. Then inspect
`resolved_config.yaml`, `metadata_used.tsv`, `design_matrix.tsv`, and
`count_source.txt`. Fix the root cause; do not create the `.done` marker manually.

---

## 19. Adding another species

Supporting a fourth species is a small integration project, not a one-line config
change. At minimum:

1. Add a complete block to `config/species.yaml` with FASTA, GTF, STAR index,
   transcript FASTA, Salmon index, chromosome sizes, BED12, housekeeping-gene
   BED, tx2gene, refFlat, OrgDb, KEGG code, and assembly identifiers.
2. Add versioned download and index logic to
   `resources/download_references.sh` and its species dispatch.
3. Add the appropriate organism annotation package to
   `workflow/envs/deseq2.yaml`.
4. Confirm that the R species loader recognizes and loads that package.
5. Verify transcript/gene identifier mapping and KEGG support.
6. Test reference preparation, strict preflight, Snakemake DAG resolution, strand
   inference, featureCounts, Salmon/tximport, and enrichment with a small dataset.
7. Update the public species table only after those checks pass.

If a suitable OrgDb or KEGG organism is unavailable, document and implement an
alternative annotation strategy rather than borrowing mappings from another
species.

---

## 20. Completion checklist

An analysis is ready for interpretation or transfer when all of the following are
true:

- [ ] Biological units, replication, comparison direction, and covariates are
      scientifically justified.
- [ ] FASTQ pairs, sample IDs, species resources, and identifier types passed the
      strict preflight.
- [ ] The design matrix is full rank and the intended reference/comparison levels
      were validated.
- [ ] MultiQC and underlying reports were reviewed before DE interpretation.
- [ ] Strandedness calls are confident or an explicit protocol-supported override
      is documented.
- [ ] Any sample investigation or exclusion is supported by multiple evidence
      sources and recorded.
- [ ] `resolved_config.yaml`, `design_matrix.tsv`, `metadata_used.tsv`,
      `results_names.txt`, `count_source.txt`, and `sessionInfo.txt` match the
      reported analysis.
- [ ] DE statements include comparison direction, adjusted p-value, effect size,
      and uncertainty/context.
- [ ] Heatmap display limits were not mistaken for the total DEG set.
- [ ] Enrichment was interpreted with the tested-gene universe, ranking direction,
      mapping limitations, and pathway redundancy in mind.
- [ ] Salmon and StringTie outputs were not described as transcript-level DE or
      differential transcript usage.
- [ ] Software specifications, reference releases, logs, and final results were
      archived together.

At this point the workflow has produced a reproducible statistical analysis, not
the final biological truth. The final step is to integrate these results with the
experimental system, prior evidence, and appropriate validation.
