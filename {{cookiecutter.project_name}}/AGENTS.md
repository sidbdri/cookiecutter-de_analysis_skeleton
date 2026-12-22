# Agent guide

General rules for this type of project. This file belongs to the template and is overwritten when the project is recreated, so keep project facts and decisions in `PROJECT.md`, not here.

## Start here

- Read `PROJECT.md` first. If a fact you need is still `TODO`, ask; do not guess.
- When you learn a lasting fact or a decision is made, record it in `PROJECT.md`.

## Safety

- On the server, default to read-only: inspect files and logs, and do not start runs or change files unless asked.
- Never change raw data. Files under `data/` are often symlinks to shared raw data or references.
- Never overwrite or delete anything in `results/` unless asked. Re-running a step overwrites its earlier output, and some steps delete the old output folder first.
- Do not install packages or change `renv.lock`, `requirements.txt`, reference files or tool versions unless asked. Dependencies belong in the docker image.
- Do not remove or bypass the `exit;` in `run_analysis.sh` unless asked. It stops the run so that QC can be reviewed before the downstream analysis.
- Do not run `recreate_project.py` unless asked. It renders the template over the project, and the setup that follows regenerates the per-species scripts, including `meta_data_<species>.R`.

## Working and reporting

- Never silently drop a sample. For a suspected outlier, compare the results with and without it, and record the decision and reason in `PROJECT.md`.
- When reporting a result, give the file path, comparison, filters and n (samples per group).
- Separate what the data show from how you interpret it.
- Keep changes surgical: change only what the task needs.
- Say what you ran and what you did not run or could not check.

## Bulk RNA-seq rules

- The experimental design is edited in `meta_data_<species>.R`: samples in `SAMPLE_DATA`, comparisons in `COMPARISON_TABLE`.
- For a comparison `A_vs_B`, set `condition` to A and `condition_base` to B. A positive `.l2fc` then means higher in A. The direction comes from these two columns, not from the name, so check them.
- `.l2fc` is the DESeq2 estimate, shrunken unless the formula has an interaction. `.raw_l2fc` is the plain ratio of mean normalised counts and ignores the other terms in the formula.
- The tested condition must be the last term of the formula, e.g. `~batch + genotype`. For an interaction formula, the last coefficient is tested and `INTERACTION_TABLE` must be filled in.
- Check strandedness before DE. `strand.txt` is detected from the first sample only and reused on later runs; `strandness_qc.py` then checks every sample against the Picard metrics.
- Check PCA, sex and batch before trusting DE results. The PCA and sex-marker (Xist, Ddx3y) plots are made at the start of `diff_expr_<species>.R`.
- For novel or cryptic exons, use the rMATS `JC` results, not `JCEC`: JCEC does not count exon-body reads of unannotated exons.
- For rMATS, `IncLevelDifference` is A minus B. In `AS_summary_<species>.csv`, `Up_regulated` counts events with a negative value, i.e. lower inclusion in A, so take the direction from `IncLevelDifference`.
{%- if cookiecutter.species.split(' ')|length > 1 %}
- This project has several species ({{ cookiecutter.species.split(' ')|join(', ') }}). Each has its own R scripts and result files, so always say which species a result is for. `sample_data.csv` has no species in its name and holds only the species that was run last.
{%- endif %}
{%- if cookiecutter.sargasso == "yes" %}
- Reads are separated by species with Sargasso. Check the filtering summary in `results/sargasso/filtered_reads/`, and use `MISASSIGNMENT_SAMPLE_REFERENCE_TABLE` when cross-species misassignment could explain a result.
{%- endif %}

## Pipeline map

1. `initial_setup.sh`: one-off setup. Links the data and references, and runs `project_setup.sh` to create the per-species scripts.
2. `run_analysis.sh`: runs Snakemake and the strandedness check, then stops at `exit;`. The R scripts and packaging of the results come after it.
{%- if cookiecutter.sargasso == "yes" %}
   - `Snakefile.multispecies_analysis`: Sargasso (mapping and species separation), Salmon, MultiQC.
{%- else %}
   - `Snakefile.singlespecies_analysis`: mapping, Salmon, MultiQC.
{%- endif %}
   - `Snakefile.common`: FastQC, featureCounts, Picard.
3. `diff_expr_<species>.R`: gene-level QC plots, DESeq2, GO, Reactome and gene set tests.
4. `diff_expr_tx_<species>.R`: transcript-level DE from Salmon.
5. `rMATS_<species>.R` (splicing) and `wgcna_<species>.R` (co-expression): optional, commented out in `run_analysis.sh`.

Shared functions are in `deseq.R`, `qc.R`, `enrichment_tests.R`, `gene_set_tests.R` and `reactome.R`. Paths and tool versions are in `snake_variables.py`.

## Main result files

- `multiqc_report.html`: sequencing and mapping QC.
- `results/final_bams/`, `results/read_counts/`, `results/salmon_quant/<species>/`: BAMs, gene counts, transcript quantification.
- `results/differential_expression/`
  - `de_gene/deseq2_results_fpkm_<species>.csv`, `deseq2_results_count_<species>.csv`: DE results with FPKMs or normalised counts.
  - `de_gene/de_summary_<species>.csv`: formula, samples and number of DE genes for each comparison.
  - `graphs/`: PCA, heatmaps, marker genes and plots for each comparison.
  - `enrichment_tests/`, `reactome/`, `gene_set_tests/`: functional analysis.
  - `de_rmats/`: rMATS summary and event tables.
- `results/differential_expression_tx/de_tx/`: transcript-level DE results.
- `results/Rworkspace/diff_expr_<species>.RData`: saved R objects.
