# RNA_ChIP_snake

Configurable Snakemake workflow for single-end human bulk RNA-seq, pairwise differential expression and optional CPM-normalized bigWig tracks for integration with ChIP-seq. Based on the original FastQC → STAR → HTSeq-count → DESeq2 workflow. ChIP-seq peak calling itself is not included.

## Recommended analysis: strict independent pairwise contrasts

The current experiment uses `Snakefile.cohorts` with `samples.pairwise.example.tsv`.
There are 34 biological samples, 19 unique contrasts, and four aggregate tables.
Each contrast gets its own filtered count matrix, DESeq2 size factors and dispersions.
No cohort-wide normalization or PCA is used.

| Cohort | Conditions | Sequencing year(s) | Contrasts |
|---|---|---|---:|
| HEK_2016 | WT old, K42R, Kaiso KO | 2016 | 3 |
| HEK_2025 | WT, TRIM28 KO | 2025 | 1 |
| Caki-1 | WT, TRIM28 KO, DKO, E535, K42R, Kaiso KO | 2019/2021/2023 | 15 |

Caki Kaiso KO replicate 1 is excluded; K42R has four replicates. The `year` field
is included in the manifest. Cross-year Caki contrasts are descriptive because
sequencing year and genotype are confounded (11 contrasts).

See [README_cohorts.md](README_cohorts.md) for sample membership, prerequisites,
raw count reuse, strict criteria, SLURM and output details.

```bash
cp samples.pairwise.example.tsv samples.pairwise.tsv
# Edit config.yaml and provide the directory containing the bulk FASTQs.
snakemake -s Snakefile.cohorts --configfile config.yaml --use-conda --cores 16 --config bulk_reads_dir=/path/to/bulk -n
snakemake -s Snakefile.cohorts --configfile config.yaml --use-conda --cores 16 --resources mem_mb=40000 --config bulk_reads_dir=/path/to/bulk --rerun-incomplete
```

The four CSV/XLSX files are `all_HEK_2016`, `all_HEK_2025`, `all_Caki`,
and `Caki_DKO_vs_TRIM_KO` under `results/pairwise/`. The last is the same strict
contrast already in all_Caki, not an additional fit. All normalized sample
columns and statistics have explicit contrast prefixes in the machine CSVs. Clean presentation CSVs are in `results/pairwise/tables/`; XLSX and Colab exports use ENSEMBL, SYMBOL, contrast-specific normalized counts, followed by six numeric statistics per contrast, with no technical flags or color fills. See README_cohorts.md for the shrinkage convention.

### Google Colab (current four-table schema)

[Open RNA_pairwise_GO_KEGG.ipynb in Colab](https://colab.research.google.com/github/poandrej23-netizen/RNA_ChIP_snake/blob/main/notebooks/RNA_pairwise_GO_KEGG.ipynb).
Upload the four CSVs to `/content`. The notebook creates XLSX, pair-local QC and
DE plots, GO/KEGG tables and figures. The DKO/TRIM28 contrast is not tested twice.
Strict analysis uses IHW padj < 0.01 and absolute apeglm-shrunk log2FC > 1.
The historical workbook/three-table notebook is not compatible with the new schema.

The 19-contrast DAG was dry-run using Snakemake 9.27.2 and dummy files. Python
integration tests passed with synthetic data; actual R/SLURM execution requires
the lab server and DESeq2, IHW and apeglm.

## Legacy all-pairs workflow

The following sections document the original generic workflow. Do not use its mixed-year HEK comparisons for the current experiment.

## Quick start

Requirements: Linux, Conda/Mamba, Snakemake 8 or 9, an existing STAR index and a matching human GTF. Use the same genome assembly and annotation release for all samples. The original analysis used hg38 / GENCODE v46 basic. The workflow does not download or build references.

```bash
git clone https://github.com/poandrej23-netizen/RNA_ChIP_snake.git
cd RNA_ChIP_snake
conda create -n rna-snake -c conda-forge -c bioconda snakemake=8
conda activate rna-snake
cp config.example.yaml config.yaml
cp samples.example.tsv samples.tsv
# Edit config.yaml and samples.tsv for your machine.
snakemake --configfile config.yaml --cores 16 --resources mem_mb=40000 --use-conda -n
snakemake --configfile config.yaml --cores 16 --resources mem_mb=40000 --use-conda --rerun-incomplete
```

Adjust cores and memory to your machine; a human STAR index usually requires substantial RAM. The example reserves 40,000 MB per STAR job in the scheduler; this is not a hard limit or guarantee of actual memory use. Avoid launching multiple STAR jobs unless memory allows it. Environment specifications are provided but not fully locked; solve them before production use. Use the STAR version compatible with your index, or rebuild the index. On a machine with software installed in PATH, the workflow can also be run without `--use-conda`.

## Configuration

| Key | Meaning |
|---|---|
| samples | Tab-separated sample metadata |
| star_index | Directory containing a STAR index |
| gtf | Matching GTF annotation |
| output_dir | Output root, default results |
| star_threads | Threads per STAR job |
| star_mem_mb | Scheduler memory reservation per STAR job (MB) |
| strandedness | HTSeq library strandedness: no, yes, reverse; verify library protocol |
| padj | Basic GO input gene adjusted p-value cutoff (default 0.05) |
| log2fc | Basic GO input gene absolute log2 fold-change cutoff (default 1) |

Paths may be absolute or relative to the Snakemake working directory. No institution-specific paths are committed. Local config and sample files, raw data and default results are gitignored. Use `--directory` to run in a separate working directory if needed; input paths are resolved from that directory, not from the location of the Snakefile or sample sheet.

### Sample sheet

One row per biological sample, with columns `sample`, `cell_line`, `condition`, `fastq`. Separate multiple technical FASTQ parts belonging to the **same** sample using semicolons. An optional `batch` column can be filled for every sample; each pair uses `~ batch + condition` if more than one batch is present. Confounded designs fail explicitly. Do not use biological clone IDs as batch automatically.

The example includes 21 biological samples and 24 single-end FASTQs. The DKO paths are placeholders for the two sequencing parts of each of three clones; edit them to match your local files. For a given clone, both parts must originate from the same biological library; do not merge separate biological replicates or paired-end mates. Concatenating gzip members preserves reads. Single-part samples use symlinks to avoid copying raw files. Temporary prepared FASTQs are cleaned by Snakemake after use.

Example contrasts (numerator vs denominator; positive log2FC = higher in the first group):

| Cell line | Comparisons |
|---|---|
| Caki | Trim_KO vs WT; DKO vs WT; DKO vs Trim_KO |
| HEK | K42R vs WT; Kaiso_KO vs WT; Trim_KO vs WT; Kaiso_KO vs K42R; Trim_KO vs K42R; Trim_KO vs Kaiso_KO |

All unordered pairs are generated within each cell line; WT is the reference wherever present. Other comparisons follow condition order in the sample sheet (later vs earlier). No cross-cell-line contrasts, reversed duplicates or unavailable single-Kaiso-KO Caki group are invented. The generated `comparisons.tsv` records the sample membership and direction.

## Workflow and outputs

1. Prepare/merge FASTQ parts and run FastQC.
2. Align single-end reads with STAR (sorted BAM, mismatch fraction 0.05, original parameters).
3. Count genes with HTSeq using exon/gene_id defaults and configurable strandedness.
4. Merge count files by GeneID, checking identical gene sets; exclude HTSeq summary rows from the matrix.
5. For each pair, use the original separate `script/deseq.R` and `script/deseq_strict.R` scripts with the six samples from that contrast (or all replicates of the two conditions in an expanded design). No pooling across cell lines or fitting a global model. The default design is `~ condition`.
6. Basic: no explicit gene prefilter; standard DESeq2 Wald test with the original `results(dds, contrast=...)` defaults (including independent filtering and BH adjustment). The original `padj` and `log2fc` settings control the GO input gene selection, not the `results()` alpha (DESeq2 default). The result CSV includes normalized counts (`norm_` columns) and version-stripped `ensembl_id` for each row. Despite the historical `annotated` filename, it does not map symbols.
7. Strict: prefilter genes with at least 10 reads in at least the size of the smaller group; test absolute log2FC greater than 1 (`greaterAbs`), with `filterFun=ihw`, `alpha=0.01`. Shrink LFC with apeglm using the original threshold-test result object. Export both unshrunk and shrunk tables. Strict volcano/GO gene selection uses adjusted p-value < 0.01 and absolute shrunk log2FC > 1. These strict cutoffs are fixed as in the original script, independent of basic configuration.
8. In both modes, PCA uses log2(normalized counts + 1), removes zero-variance genes, and runs FactoMineR PCA with unit scaling. GO uses Ensembl IDs, `ont="ALL"` (BP, MF, CC), BH adjustment, `pvalueCutoff=0.05`, `qvalueCutoff=0.2`, separately for up/down genes. The basic background is all result gene IDs; strict background is IDs with nonmissing adjusted p-values in the shrunk table. This preserves the original definitions, including their differences.

The original two R scripts are restored, with only integration/robustness changes: optional batch model (default off), sample validation, explicit printing of ggplot objects to PDF, a corrected basic PCA title, safe handling of NULL GO results, and sanitized strict coefficient names. The original CSV schemas, PCA and enrichment methods and significance thresholds are preserved. Adjusted p-values are per contrast, not across the nine comparisons. Normalized counts are calculated separately for each fit, not jointly across conditions. The count matrix now excludes HTSeq technical summary rows (`__*`), unlike the original shell paste rule; this is intentional and may change the estimates compared with older results if those rows were included. Package versions can also change numerical results.

```text
results/
  comparisons.tsv
  qc/                   FastQC HTML/ZIP per sample
  bams/                 STAR BAMs and alignment statistics
  counts/               Per-sample counts and final_counts.tsv
  deseq/                Basic DE, normalized counts, PCA, GO CSV/PDF
                        and strict GO CSV/PDF (suffix _strict)
  deseq_strict/         Threshold-test DE, apeglm, normalized counts,
                        PCA, volcano plots
  wigs/                 Optional sample/group CPM bigWigs
```

Run coverage separately if needed:

```bash
snakemake coverage --configfile config.yaml --cores 16 --resources mem_mb=40000 --use-conda
```

CPM tracks are unstranded and averaged across biological replicates; they are for visualization, not differential testing.

## Interpretation and quality control

Review FastQC, STAR Log.final.out, and HTSeq summary rows before interpreting DE results. Verify sample labels, single-end layout, strandedness, reference compatibility, and technical/biological replicate definitions. The example uses the supplied current HEK WT samples; it does not silently substitute the earlier HEK_WT_old samples.

The DKO sequencing runs may differ from the WT and single-KO libraries in batch, preparation, or clone history. Merging technical runs does not correct batch effects. If batch is completely confounded with genotype, the biological effect is not independently identifiable. Check the actual design and metadata before drawing conclusions, particularly for DKO vs WT / TRIM28 KO. Pairwise comparisons do not establish a TRIM28 × Kaiso interaction: a factorial interaction test would require the missing Caki single-Kaiso-KO condition.

## Validation status

The Python metadata/comparison logic and count matrix construction can be checked without bioinformatics dependencies (`python tests/test_workflow_logic.py`). Review and dry-run on the target system before production analysis. The original R scripts were supplied and integrated. Raw FASTQs and references are not included. R execution, environment resolution, full Snakemake DAG and end-to-end numerical equivalence have not been tested here.
