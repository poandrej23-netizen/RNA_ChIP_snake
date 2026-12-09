# Strict pairwise RNA-seq workflow (current experiment)

Use `Snakefile.cohorts` with the **new** `samples.pairwise.example.tsv` manifest.
The old cohort-wide workflow and its three CSV/Colab schema are superseded.
Previous results in `results/cohorts/` and `results/deseq*/` are not overwritten.

| Cohort | Conditions (biological replicates) | Sequencing years | Pairs |
|---|---|---|---:|
| HEK_2016 | WT old (3), K42R (3), Kaiso KO (3) | 2016 | 3 |
| HEK_2025 | WT (3), TRIM28 KO (3) | 2025 | 1 |
| Caki | WT (3), TRIM28 KO (3), DKO (3), E535 (3), K42R (4), Kaiso KO (3) | WT/Kaiso KO 2019; E535 2021; other 2023 | 15 |

34 biological samples, 19 unique contrasts. All unordered pairs within each cohort;
no cross-year HEK pairs and no cross-cell-line comparisons. Positive log2FC means
higher expression in the numerator (before _vs_; denominator follows).
Caki Kaiso KO replicate 1 is deliberately excluded, replicates 2–4 retained.
Caki E535 clones 4/7/33 and DKO clones 1/4/6 are independent biological replicates.
Caki K42R has four biological replicates (no downsampling).

## Setup and launch

Copy the new manifest to a new local filename, leaving the previous sample sheet intact.
Edit if the actual FASTQ names differ. The placeholder `{bulk}` is expanded using
`bulk_reads_dir` from config; no cluster-specific paths are committed.

```bash
cp samples.pairwise.example.tsv samples.pairwise.tsv
# Check that the existing R environment has all strict dependencies:
conda run -n rna Rscript -e 'library(DESeq2); library(IHW); library(apeglm)'
# If necessary, use --config deseq_env=envs/pairwise_strict.yaml
conda activate snakemake
export PATH="$(conda info --base)/bin:$PATH"
export SLURM_EXPORT_ENV=ALL

snakemake -s Snakefile.cohorts --configfile config.yaml --use-conda --cores 16 \
  --config bulk_reads_dir=/path/to/bulk -n
snakemake -s Snakefile.cohorts --configfile config.yaml --use-conda \
  --executor slurm --jobs 5 --cores 16 \
  --default-resources slurm_partition=YOUR_CPU_PARTITION mem_mb=4000 runtime=120 \
  --latency-wait 120 --rerun-incomplete --config bulk_reads_dir=/path/to/bulk
```

If existing **raw HTSeq counts** have verified matching sample identities, STAR
parameters, library strandedness and GTF, add `reuse_pairwise_counts=True`.
First looks for the exact reuse_count_id under results/cohorts/counts and then
results/counts. Never reuses size factors, normalized matrices or DE results.
Rows for new reads have blank reuse IDs. DKO IDs match the previous cohort
workflow, not legacy DKO_1/2/3 aliases. Default false forces separate raw count
generation. STAR/HTSeq outputs for new samples are shared between contrasts;
no redundant alignment for the same sample. Use identical reference/annotation
for all samples. The new add-on does not run FastQC; inspect QC and library
strandedness separately.

Excel is enabled by default and uses a separate lightweight XlsxWriter environment
(no R Excel packages). If package installation fails on the cluster, add
`pairwise_excel=False` to the --config arguments to produce all CSVs only, then
convert in Colab. An existing named R environment can be selected using deseq_env.

## Statistical mechanics

For **each pair** independently:
1. Merge only its 6 or 7 raw count files by exact versioned gene IDs; discard HTSeq
   summary rows. Reject different gene sets.
2. Retain genes with >=10 counts in at least min(n_control,n_treatment) samples.
3. Construct a new DESeqDataSet with design ~condition; fit DESeq2 on retained genes
   only, estimating size factors/dispersion from this pair. No overall normalization,
   common dispersions, VST, or post-hoc recentering.
4. Wald threshold test: lfcThreshold=1, altHypothesis="greaterAbs",
   filterFun=ihw, alpha=0.01, with explicit numerator/denominator.
5. Apply apeglm shrinkage to the condition coefficient, retaining original IHW
   pvalue/padj. Strict Up/Down: padj < 0.01 and shrunk LFC > 1 / < -1.
   Raw LFC/SE, shrunk LFC/SE and threshold-test stat/pvalue/padj all retained.
6. Export DESeq2 normalized counts for each sample (raw/size factor) and size factors
   from this pair. Full gene list retained: prefiltered genes have blank numerical
   results and status Filtered; retained genes with unavailable inference are
   Not_tested; tested nonsignificant genes are NS.

Only a separate optional, fully specified and identifiable batch covariate is
included if present. The year column is metadata, never automatically used as a
batch term: sequencing year is perfectly confounded with condition in 11 Caki
contrasts. A year coefficient cannot remove this confounding. Those contrasts
are requested descriptive comparisons, not clean estimates of genotype effects.
Same-year contrasts can have other batch/clone/library confounders as well.
Pairwise FDR is not a global 19-contrast FDR.

## Outputs

```text
results/pairwise/
  comparisons.tsv
  strict/<comparison>.csv
  strict/<comparison>.size_factors.csv
  matrices/<comparison>.tsv
  counts/<sample>.counts
  bams/<sample>Aligned.sortedByCoord.out.bam
  tables/<collection>.csv  # clean presentation CSVs
  all_HEK_2016.csv / .xlsx
  all_HEK_2025.csv / .xlsx
  all_Caki.csv / .xlsx
  Caki_DKO_vs_TRIM_KO.csv / .xlsx
```

The four root CSV aggregates are machine-readable wide tables keyed by GeneID, ENSEMBL and SYMBOL.
Every other header has a contrast prefix, e.g.
`Caki_DKO_vs_TRIM28_KO__norm_Caki_DKO_cl1` and
`Caki_DKO_vs_TRIM28_KO__padj`. A WT sample may have different normalized values
in different contrasts, as it should. The DKO/TRIM28 aggregate copies its exact
existing strict pair results (no refit). The gene order and metadata must match
across pair files, or aggregation fails. No gene statistics are averaged.

Clean presentation CSVs are additionally written to `results/pairwise/tables/` (no additional packages needed). The root XLSX files, when enabled, use the same clean layout: `ENSEMBL`, `SYMBOL`, normalized sample columns, then six metrics per contrast (`baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`). Sample columns use a contrast suffix, e.g. `WT_1__trim28_ko_vs_wt` (no shared normalization). Displayed LFC and SE are apeglm-shrunk; test statistics and p/padj remain the strict IHW threshold-test values. Raw LFC/SE, filter and status remain available in the machine CSV and are excluded from presentation tables. No fills, no technical flags, blank missing values. Colab creates these clean CSV/XLSX pairs from the unchanged machine-readable CSV inputs. To regenerate presentation CSVs from existing machine CSVs without Snakemake or any new packages:

```bash
for name in all_HEK_2016 all_HEK_2025 all_Caki Caki_DKO_vs_TRIM_KO; do
  python script/pairwise_excel.py "results/pairwise/$name.csv" "results/pairwise/tables/$name.csv"
done
```

## Colab post-analysis

[Open RNA_pairwise_GO_KEGG.ipynb](https://colab.research.google.com/github/poandrej23-netizen/RNA_ChIP_snake/blob/main/notebooks/RNA_pairwise_GO_KEGG.ipynb).
Upload the four **new** CSVs from results/pairwise directly to /content.
Run all cells. The notebook installs missing Python libraries, validates the
new schema, exports XLSX, and plots pair-specific PCA, sample correlations,
volcano/MA and heatmaps. There is no cohort-wide PCA on incompatible normalized data.
The DKO/TRIM28 standalone table is checked against all_Caki and not tested twice.

GO BP/MF/CC (Enrichr 2023) and human KEGG 2021 are downloaded/cached as GMT.
ORA is calculated locally for strict Up and Down lists separately: contrast-specific
tested, uniquely mapped and annotated genes as background, hypergeometric test
and BH correction within each library/direction/contrast; default ORA FDR < 0.05.
Up to 152 analysis slots (19 x 4 x 2), with empty lists recorded rather than
fabricated enrichment. Dot plots and gene–term membership networks use significant
terms. All results and exact GMT snapshots are packaged into a ZIP.

Tests: `python tests/test_pairwise.py`, `python tests/test_pairwise_notebook.py`.
These use synthetic data. Actual R/SLURM results require running on the lab server.
The old notebook RNA_cohort_GO_KEGG.ipynb is only for the historical three-table schema.
