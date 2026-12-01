import csv
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from snakemake.exceptions import WorkflowError

# All input paths are supplied through configuration or the sample sheet.
def required(key):
    if not config.get(key):
        raise WorkflowError(f"Missing config key: {key}. Use --configfile config.yaml")
    return str(config[key])

SHEET = required("samples")
GENOME = required("star_index")
GTF = required("gtf")
OUT = str(config.get("output_dir", "results")).rstrip("/")
THREADS = int(config.get("star_threads", 16))
STAR_MEM = int(config.get("star_mem_mb", 40000))
PADJ = float(config.get("padj", 0.05))
LFC = float(config.get("log2fc", 1))
STRANDED = str(config.get("strandedness", "no"))
if "min_count" in config and config["min_count"] != 10:
    raise WorkflowError("Original strict analysis uses a fixed min_count of 10; remove min_count from config")
if not OUT or OUT == "." or THREADS < 1 or STAR_MEM < 1 or not 0 < PADJ < 1 or LFC <= 0:
    raise WorkflowError("Invalid output directory, resources or DE thresholds")
if STRANDED not in {"yes", "no", "reverse"}:
    raise WorkflowError("strandedness must be yes, no or reverse")

SAMPLES = {}
GROUPS = defaultdict(lambda: defaultdict(list))
used_reads = set()
valid_name = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
with open(SHEET, newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    if not {"sample", "cell_line", "condition", "fastq"} <= set(reader.fieldnames or []):
        raise WorkflowError("Sample TSV requires sample, cell_line, condition, fastq columns")
    for row in reader:
        sample, cell, condition = (row[k].strip() for k in ("sample", "cell_line", "condition"))
        if not all(valid_name.fullmatch(x) for x in (sample, cell, condition)):
            raise WorkflowError(f"Invalid sample/cell/condition name: {row}")
        if "_vs_" in cell or "_vs_" in condition:
            raise WorkflowError("Cell and condition names cannot contain _vs_")
        if sample in SAMPLES:
            raise WorkflowError(f"Duplicate sample: {sample}")
        reads = [p.strip() for p in row["fastq"].split(";")]
        if not all(p.endswith((".fastq.gz", ".fq.gz")) for p in reads):
            raise WorkflowError(f"Expected gzip FASTQ(s) for {sample}")
        for path in reads:
            canonical = Path(path).resolve()
            if canonical in used_reads:
                raise WorkflowError(f"Repeated FASTQ: {path}")
            used_reads.add(canonical)
        SAMPLES[sample] = {"reads": reads, "batch": (row.get("batch") or "").strip()}
        GROUPS[cell][condition].append(sample)

if not SAMPLES:
    raise WorkflowError("Empty sample sheet")
USE_BATCH = any(s["batch"] for s in SAMPLES.values())
if USE_BATCH and not all(s["batch"] for s in SAMPLES.values()):
    raise WorkflowError("If batch is provided, every sample must have a batch")
COMPARISONS = {}
for cell, conditions in GROUPS.items():
    if len(conditions) < 2:
        raise WorkflowError(f"At least two conditions needed for {cell}")
    for condition, samples in conditions.items():
        if len(samples) < 2:
            raise WorkflowError(f"At least two biological replicates needed: {cell}/{condition}")
    ordered = sorted(conditions, key=lambda c: c != "WT")
    for control, treatment in combinations(ordered, 2):
        name = f"{cell}_{treatment}_vs_{control}"
        if name in COMPARISONS:
            raise WorkflowError(f"Comparison name collision: {name}")
        ids = conditions[control] + conditions[treatment]
        COMPARISONS[name] = dict(control=conditions[control], treatment=conditions[treatment],
                                 control_name=control, treatment_name=treatment,
                                 batch=[SAMPLES[s]["batch"] for s in ids] if USE_BATCH else [])
SAMPLE_IDS = list(SAMPLES)
COMP_IDS = list(COMPARISONS)
GROUP_IDS = {}
for cell, conditions in GROUPS.items():
    for condition, ids in conditions.items():
        key = f"{cell}_{condition}"
        if key in GROUP_IDS:
            raise WorkflowError(f"Group name collision: {key}")
        GROUP_IDS[key] = ids

def p(path):
    return f"{OUT}/{path}"

def compare(wc, key):
    return COMPARISONS[wc.comparison][key]

BASIC = ["DESeq2_results_annotated.csv", "normalized_counts.csv", "pca_plot.pdf",
         "GO_enrichment_up.csv", "GO_enrichment_down.csv", "GO_dotplot_up.pdf", "GO_dotplot_down.pdf", "processed.done"]
STRICT = ["DESeq2_strict_results.csv", "DESeq2_strict_shrunk.csv", "normalized_counts.csv",
          "pca_plot.pdf", "volcano_plot.pdf", "processed.done"]
STRICT_GO = ["GO_enrichment_up_strict.csv", "GO_enrichment_down_strict.csv",
             "GO_dotplot_up_strict.pdf", "GO_dotplot_down_strict.pdf"]

rule all:
    input:
        p("counts/final_counts.tsv"), p("comparisons.tsv"),
        expand(p("qc/{sample}_fastqc.{ext}"), sample=SAMPLE_IDS, ext=["html", "zip"]),
        expand(p("deseq/{comparison}_{suffix}"), comparison=COMP_IDS, suffix=BASIC + STRICT_GO),
        expand(p("deseq_strict/{comparison}_{suffix}"), comparison=COMP_IDS, suffix=STRICT)

rule comparison_manifest:
    input: SHEET
    output: p("comparisons.tsv")
    run:
        with open(output[0], "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["comparison", "control", "treatment", "control_samples", "treatment_samples"])
            for name, comp in COMPARISONS.items():
                writer.writerow([name, comp["control_name"], comp["treatment_name"],
                                 ";".join(comp["control"]), ";".join(comp["treatment"])])

rule prepare_reads:
    input: lambda wc: SAMPLES[wc.sample]["reads"]
    output: temp(p("prepared/{sample}.fastq.gz"))
    run:
        import shutil
        target = Path(output[0])
        if len(input) == 1:
            target.symlink_to(Path(input[0]).resolve())
        else:
            # Concatenate gzip members; zcat and modern FastQC read all members.
            with target.open("wb") as dest:
                for source in input:
                    with open(source, "rb") as src:
                        shutil.copyfileobj(src, dest, length=1024 * 1024)

rule fastqc:
    input: p("prepared/{sample}.fastq.gz")
    output:
        html=p("qc/{sample}_fastqc.html"), zip=p("qc/{sample}_fastqc.zip")
    params: outdir=p("qc")
    threads: 4
    conda: "envs/fastqc.yaml"
    shell: "fastqc -t {threads} -o {params.outdir:q} {input:q}"

rule star_align:
    input:
        reads=p("prepared/{sample}.fastq.gz"),
        index=[str(Path(GENOME) / x) for x in ("Genome", "SA", "SAindex", "genomeParameters.txt")]
    output:
        bam=p("bams/{sample}Aligned.sortedByCoord.out.bam"),
        metrics=p("bams/{sample}Log.final.out")
    params:
        genome=GENOME, prefix=p("bams/{sample}")
    threads: THREADS
    resources: mem_mb=STAR_MEM
    conda: "envs/star.yaml"
    shell:
        """
        STAR --runThreadN {threads} \
             --genomeDir {params.genome:q} \
             --readFilesCommand zcat \
             --readFilesIn {input.reads:q} \
             --outSAMtype BAM SortedByCoordinate \
             --outFileNamePrefix {params.prefix:q} \
             --outFilterMismatchNoverLmax 0.05
        """

rule htseq_count:
    input:
        bam=p("bams/{sample}Aligned.sortedByCoord.out.bam"), gtf=GTF
    output: p("counts/{sample}.counts")
    params: stranded=STRANDED
    conda: "envs/htseq.yaml"
    shell: "htseq-count -f bam -r pos -s {params.stranded:q} {input.bam:q} {input.gtf:q} > {output:q}"

rule combine_counts:
    input: expand(p("counts/{sample}.counts"), sample=SAMPLE_IDS)
    output: p("counts/final_counts.tsv")
    params: samples=SAMPLE_IDS
    script: "script/combine_counts.py"

rule run_deseq:
    input:
        counts=p("counts/final_counts.tsv"), manifest=p("comparisons.tsv")
    output:
        res_annotated=p("deseq/{comparison}_DESeq2_results_annotated.csv"),
        norm_counts=p("deseq/{comparison}_normalized_counts.csv"),
        pca_plot=p("deseq/{comparison}_pca_plot.pdf"),
        go_up=p("deseq/{comparison}_GO_enrichment_up.csv"),
        go_down=p("deseq/{comparison}_GO_enrichment_down.csv"),
        plot_up=p("deseq/{comparison}_GO_dotplot_up.pdf"),
        plot_down=p("deseq/{comparison}_GO_dotplot_down.pdf"),
        done=touch(p("deseq/{comparison}_processed.done"))
    params:
        control_samples=lambda wc: compare(wc, "control"),
        treatment_samples=lambda wc: compare(wc, "treatment"),
        control_name=lambda wc: compare(wc, "control_name"),
        treatment_name=lambda wc: compare(wc, "treatment_name"),
        batch=lambda wc: compare(wc, "batch"),
        padj=PADJ, log2fc=LFC
    conda: "envs/deseq2.yaml"
    script: "script/deseq.R"

rule run_deseq_strict:
    input:
        counts=p("counts/final_counts.tsv"), manifest=p("comparisons.tsv")
    output:
        res_strict=p("deseq_strict/{comparison}_DESeq2_strict_results.csv"),
        res_shrunk=p("deseq_strict/{comparison}_DESeq2_strict_shrunk.csv"),
        norm_counts=p("deseq_strict/{comparison}_normalized_counts.csv"),
        pca_plot=p("deseq_strict/{comparison}_pca_plot.pdf"),
        volcano_plot=p("deseq_strict/{comparison}_volcano_plot.pdf"),
        go_up=p("deseq/{comparison}_GO_enrichment_up_strict.csv"),
        go_down=p("deseq/{comparison}_GO_enrichment_down_strict.csv"),
        plot_up=p("deseq/{comparison}_GO_dotplot_up_strict.pdf"),
        plot_down=p("deseq/{comparison}_GO_dotplot_down_strict.pdf"),
        done=touch(p("deseq_strict/{comparison}_processed.done"))
    params:
        control_samples=lambda wc: compare(wc, "control"),
        treatment_samples=lambda wc: compare(wc, "treatment"),
        control_name=lambda wc: compare(wc, "control_name"),
        treatment_name=lambda wc: compare(wc, "treatment_name"),
        batch=lambda wc: compare(wc, "batch")
    conda: "envs/deseq2.yaml"
    script: "script/deseq_strict.R"

# Optional tracks, generated from this workflow's BAMs, not external hardcoded BAMs.
rule coverage:
    input:
        expand(p("wigs/samples/{sample}.CPM.bw"), sample=SAMPLE_IDS),
        expand(p("wigs/groups/{group}.CPM.bw"), group=list(GROUP_IDS))

rule index_bam:
    input: p("bams/{sample}Aligned.sortedByCoord.out.bam")
    output: p("bams/{sample}Aligned.sortedByCoord.out.bam.bai")
    conda: "envs/coverage.yaml"
    shell: "samtools index {input:q} {output:q}"

rule generate_wig:
    input:
        bam=p("bams/{sample}Aligned.sortedByCoord.out.bam"),
        bai=p("bams/{sample}Aligned.sortedByCoord.out.bam.bai")
    output: wig=p("wigs/samples/{sample}.CPM.bw")
    threads: 4
    conda: "envs/coverage.yaml"
    shell: "bamCoverage -b {input.bam:q} -o {output.wig:q} --normalizeUsing CPM -p {threads}"

rule average_wigs:
    input: lambda wc: expand(p("wigs/samples/{sample}.CPM.bw"), sample=GROUP_IDS[wc.group])
    output: p("wigs/groups/{group}.CPM.bw")
    threads: 4
    conda: "envs/coverage.yaml"
    shell: "bigwigAverage -b {input:q} -o {output:q} -p {threads}"
