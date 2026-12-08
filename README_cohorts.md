# Independent RNA-seq cohort tables

Run from the root of your existing RNA_ChIP_snake working directory. This is an add-on,
not a replacement for your main Snakefile. It preserves the server-specific fixes
already made to FastQC, Conda, SLURM, and the existing analysis. It uses the
existing config.yaml (star_index, gtf, output_dir, strandedness, star_threads,
star_mem_mb, deseq_env) and envs/star.yaml and envs/htseq.yaml. Existing R environment
defaults to rna; no additional R libraries are required beyond working DESeq2.
The standalone workflow does not run the older mixed-cohort DE rules or FastQC.

## Cohorts

| Cohort | Conditions | Samples | Pairwise contrasts | Main table columns |
|---|---|---:|---:|---:|
| HEK_2016 | old WT, K42R, Kaiso_KO | 9 | 3 | 29 |
| HEK_2025 | new WT, Trim_KO | 6 | 1 | 14 |
| Caki_WT_DKO | WT, DKO | 6 | 1 | 14 |

Each cohort fits its own DESeq2 model, with ~condition by default and optional
~batch + condition if a complete, nonconfounded batch column is provided in the
cohort manifest. WT is the reference. Later conditions in the manifest form the
numerator in contrasts with earlier conditions. Unshrunk two-sided Wald tests,
independent filtering at alpha=0.1 and BH adjustment per contrast. No explicit
low-count prefilter. The six statistics per contrast match the previous table.
The display columns in the all_RNA table use VST by default, exactly as in the
previous HEK table; optional config cohort_expression: normalized replaces them
with DESeq2 normalized counts (raw / size factor). The separate normalized counts
and size factor CSVs are always written. Do not compare VST values or size factors
directly across independently normalized cohorts.

## Input and reuse

From the project root, copy cohort_samples.example.tsv to cohort_samples.tsv if you do not already have a local manifest. Edit the paths to match your machine.
The first three old WT FASTQ filenames are assumed from the old Snakefile:
data/HEK_WT_old_1.fastq.gz, ..._2.fastq.gz, ..._3.fastq.gz. Edit if your actual
filenames differ. Do not substitute the 2025 WT for those samples.
Caki WT files use the confirmed .fastq.gz extension. DKO paths in the example
are placeholders in data/dko; edit these three paths to match your local files. DKO_cl1/4/6.fastq.gz each represent an
already merged biological replicate; do not concatenate them with one another.

HEK rows specify reuse_count_id: if results/counts/<ID>.counts exists, use it.
Only reuse counts if the sample identity, preprocessing, reference/GTF and
strandedness match the new analysis. If unavailable, STAR and HTSeq run on the
specified raw FASTQ. Clear reuse_count_id for a sample to force re-alignment
from the indicated FASTQ. Setting reuse_cohort_counts: false disables all
reuse (e.g. --config reuse_cohort_counts=False, or YAML false).
Caki rows default to recomputation from the explicitly specified files; if
the earlier Caki WT counts are demonstrably from the same reads, fill their
reuse_count_id entries with Caki_WT_1, Caki_WT_2, Caki_WT_3. For DKO reuse only
if the existing counts were from exactly the same merged libraries.
Count files are joined by exact gene IDs and inconsistent gene sets fail.
Raw single-end plain/gzip FASTQ supported; no trimming or new FastQC here.
Check new reads and STAR/HTSeq QC before scientific interpretation.

## Run

Activate snakemake and make the base conda executable visible on compute jobs
as in the previous successful run. For example:
```bash
conda activate snakemake
# Ensure the base Conda executable is available on compute nodes.
export PATH="$(conda info --base)/bin:$PATH"
export SLURM_EXPORT_ENV=ALL

snakemake -s Snakefile.cohorts --configfile config.yaml --use-conda \
    --cores 16 -n

snakemake -s Snakefile.cohorts --configfile config.yaml --use-conda \
    --executor slurm --jobs 5 --cores 16 \
    --default-resources slurm_partition=YOUR_CPU_PARTITION mem_mb=4000 runtime=120 \
    --latency-wait 120 --rerun-incomplete
```

To run only a given table (with the same options), pass its CSV path as target,
e.g. results/cohorts/HEK_2025_all_RNA.csv.
Adjust partition/resources to your cluster. No changes to the original Snakefile
or config are required; optional settings are given above.

## Outputs

Under results/cohorts/ (or your configured output_dir/cohorts/):
- HEK_2016_all_RNA.csv: contrasts k42r_wt, kaiso_wt, kaiso_k42r.
- HEK_2025_all_RNA.csv: contrast trim_wt.
- Caki_WT_DKO_all_RNA.csv: contrast dko_wt.
- *_normalized_counts.csv: actual DESeq2 normalized counts (not VST).
- *_size_factors.csv: normalization factor per sample.
- matrices/, counts/, bams/: cohort-specific inputs and any new alignments.

The previous results/HEK_all_RNA.csv is deliberately NOT overwritten.
Use HEK_2016_all_RNA.csv and HEK_2025_all_RNA.csv in place of it; remove the old
mixed-cohort target from the main rule all if you previously added it.
Do not interpret cross-year comparisons as genotype effects.

The Python design and keyed count merge tests can run with python
tests/test_cohorts.py. The full Snakemake DAG and R model have not been run
on the actual server here.

## Colab post-analysis

Open [RNA_cohort_GO_KEGG.ipynb](https://colab.research.google.com/github/poandrej23-netizen/RNA_ChIP_snake/blob/main/notebooks/RNA_cohort_GO_KEGG.ipynb)
in Google Colab and upload the three main CSVs listed above directly to /content.
Run all cells. No reference genome, R or raw FASTQs are required. The notebook
installs missing Python libraries, validates the exact table schema, preserves DE
statistics, and exports three Excel workbooks with full results and DEG sheets.
Set EXPRESSION_MODE to normalized only if the original tables contain actual
normalized counts instead of VST. PCA, sample correlation, volcano/MA, gene-wise
z-score heatmaps and DE summary plots are exported as PNG/PDF.

Defaults: DESeq2 padj < 0.05 and |log2FC| >= 1; enrichment FDR < 0.05.
GO BP/MF/CC (Enrichr 2023) and human KEGG 2021 GMT libraries are downloaded once,
cached, checksummed, and copied into the result archive. Offline use: upload
those exact GMTs to /content/gene_sets. No experiment gene lists are sent to a
remote service. ORA is performed locally by hypergeometric test for up/down
genes separately with BH correction across all eligible terms (including zero
hits) for each contrast, library and direction. The background is the set of
uniquely mapped tested gene symbols annotated in the library. Duplicate tested
symbols are excluded and reported. Tested term sizes: 10–500 after background
intersection. Enrichment graphics depict gene-set membership, not physical
interactions. Non-significant terms remain in result tables. Database failures
are recorded explicitly and make the final run incomplete.

Outputs: /content/RNA_postanalysis_<timestamp>.zip containing all three XLSX
files, five enrichment workbooks, per-contrast CSVs, figures, summary tables,
gene set snapshots, input hashes, package versions and thresholds.

Offline integration test: python tests/test_notebook.py (requires numpy,
pandas, scipy, matplotlib, xlsxwriter, ipython). The test runs every notebook
cell on synthetic CSV/GMT inputs; live downloads and parsing of all four Enrichr GMTs were also verified (5407 BP,
1147 MF, 474 CC, 320 KEGG terms). A fresh Colab runtime has not been executed here. For interpretive comparisons between cohorts, remember
that distinct batch/genotype designs and independently fitted normalizations
are not directly comparable.
