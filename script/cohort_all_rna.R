# Independent cohort RNA-seq table: one DESeq2 model per cohort.
suppressPackageStartupMessages({
    library(DESeq2)
})

meta <- read.delim(snakemake@input[["samples"]], check.names = FALSE,
                   colClasses = "character", quote = "", comment.char = "")
cohort <- as.character(snakemake@params[["cohort"]])
meta <- meta[meta$cohort == cohort, , drop = FALSE]
if (!nrow(meta)) stop("No samples found for cohort: ", cohort)
stopifnot(!anyDuplicated(meta$sample), !anyNA(meta$condition))
conditions <- unique(meta$condition)
conditions <- c(intersect("WT", conditions), setdiff(conditions, "WT"))
if (length(conditions) < 2L || any(table(meta$condition) < 2L))
    stop("Need at least two conditions and two replicates per condition")
meta <- meta[order(match(meta$condition, conditions)), , drop = FALSE]
rownames(meta) <- meta$sample
meta$condition <- factor(meta$condition, levels = conditions)

raw <- read.delim(snakemake@input[["counts"]], row.names = 1,
                  check.names = FALSE)
stopifnot(all(meta$sample %in% colnames(raw)))
cts <- as.matrix(raw[!startsWith(rownames(raw), "__"), meta$sample, drop = FALSE])
stopifnot(nrow(cts) > 0L, all(is.finite(cts)), all(cts >= 0),
          all(cts == floor(cts)), all(cts <= .Machine$integer.max))
storage.mode(cts) <- "integer"

# Match the basic analysis: no expression prefilter. Optional known batch covariate.
model <- ~ condition
if ("batch" %in% names(meta)) {
    has_batch <- !is.na(meta$batch) & nzchar(trimws(meta$batch))
    if (any(has_batch) && !all(has_batch)) stop("Incomplete cohort batch metadata")
    if (all(has_batch)) {
        meta$batch <- factor(trimws(meta$batch))
        if (nlevels(meta$batch) > 1L) model <- ~ batch + condition
    }
}
mm <- model.matrix(model, meta)
if (qr(mm)$rank < ncol(mm) || nrow(mm) <= ncol(mm))
    stop("Model is confounded or has no residual degrees of freedom")
dds <- DESeqDataSetFromMatrix(countData = cts, colData = meta, design = model)
dds <- DESeq(dds)

# Save both actual DESeq2 normalized counts and optionally VST expression.
norm <- counts(dds, normalized = TRUE)
expression_mode <- as.character(snakemake@params[["expression"]])
if (!expression_mode %in% c("vst", "normalized")) stop("Invalid cohort_expression")
expr <- if (expression_mode == "vst") {
    assay(varianceStabilizingTransformation(dds, blind = FALSE))
} else norm
stopifnot(identical(rownames(expr), rownames(cts)),
          identical(colnames(expr), meta$sample))

# Strip terminal Ensembl version suffixes, as in the original DESeq2 scripts.
ids <- sub("\\.[0-9]+$", "", rownames(cts))
if (anyDuplicated(ids)) stop("Duplicate ENSEMBL IDs after removing version suffixes")
# Read the same GTF used by HTSeq; no separate Bioconductor annotation DB.
read_gtf_symbols <- function(path) {
    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con), add = TRUE)
    extract_attr <- function(x, key) {
        pattern <- paste0('(?:^|;)[[:space:]]*', key, '[[:space:]]+"([^"]+)"')
        matches <- regmatches(x, regexec(pattern, x, perl = TRUE))
        vapply(matches, function(m) if (length(m) > 1L) m[[2L]] else NA_character_, character(1))
    }
    chunks <- list()
    repeat {
        lines <- readLines(con, n = 50000L, warn = FALSE)
        if (!length(lines)) break
        lines <- lines[grepl('^[^#\\t]+\\t[^\\t]+\\tgene\\t', lines, perl = TRUE)]
        if (!length(lines)) next
        fields <- strsplit(lines, "\t", fixed = TRUE)
        if (any(lengths(fields) != 9L)) stop("Malformed GTF gene record")
        attrs <- vapply(fields, function(x) x[[9L]], character(1))
        gene_ids <- sub("\\.[0-9]+$", "", extract_attr(attrs, "gene_id"))
        gene_names <- extract_attr(attrs, "gene_name")
        keep <- !is.na(gene_ids) & !is.na(gene_names) & nzchar(gene_names)
        chunks[[length(chunks) + 1L]] <- data.frame(id = gene_ids[keep], symbol = gene_names[keep])
    }
    if (!length(chunks)) stop("No gene records found in GTF: ", path)
    mapping <- unique(do.call(rbind, chunks))
    if (!nrow(mapping)) stop("No gene_id/gene_name pairs found in GTF: ", path)
    ambiguous <- unique(mapping$id[duplicated(mapping$id)])
    if (length(ambiguous)) {
        warning(length(ambiguous), " ambiguous Ensembl IDs in GTF; SYMBOL left empty")
        mapping <- mapping[!mapping$id %in% ambiguous, , drop = FALSE]
    }
    setNames(mapping$symbol, mapping$id)
}
mapping <- read_gtf_symbols(snakemake@input[["gtf"]])
symbols <- unname(mapping[ids])
message("GTF annotation: ", sum(!is.na(symbols)), " / ", length(ids), " genes mapped")
if (all(is.na(symbols))) stop("No count-table gene IDs matched the GTF")

# Match the original workbook's compact sample and contrast labels.
label <- function(x) {
    known <- c(WT = "wt", K42R = "k42r", Kaiso_KO = "kaiso", Trim_KO = "trim", DKO = "dko")
    ifelse(x %in% names(known), unname(known[x]), tolower(x))
}
colnames(expr) <- meta$display
colnames(norm) <- meta$display
if (anyDuplicated(colnames(expr))) stop("Duplicate output sample labels")
out <- data.frame(ENSEMBL = ids, SYMBOL = symbols, expr,
                  check.names = FALSE, stringsAsFactors = FALSE)

# Same unshrunk Wald test as basic DESeq2, with a single dispersion model.
# alpha=0.1 is the default independent-filtering target in original results().
metrics <- c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
for (pair in combn(conditions, 2, simplify = FALSE)) {
    control <- pair[[1]]
    treatment <- pair[[2]]
    res <- results(dds, contrast = c("condition", treatment, control), alpha = 0.1)
    tab <- as.data.frame(res)[rownames(cts), metrics, drop = FALSE]
    names(tab) <- paste0(metrics, "_", label(treatment), "_", label(control))
    if (any(names(tab) %in% names(out))) stop("Duplicate contrast output labels")
    out <- cbind(out, tab)
}
stopifnot(nrow(out) == nrow(cts),
          ncol(out) == 2 + ncol(cts) + length(metrics) * choose(length(conditions), 2))
rownames(out) <- NULL
# Base R CSV export: no additional packages required.
path <- snakemake@output[["csv"]]
dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
write.csv(out, file = path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
message("Written ", nrow(out), " genes x ", ncol(out), " columns to ", path)

norm_table <- data.frame(ENSEMBL = ids, SYMBOL = symbols, norm,
                         check.names = FALSE, stringsAsFactors = FALSE)
write.csv(norm_table, snakemake@output[["normalized"]], row.names = FALSE,
          na = "", fileEncoding = "UTF-8")
write.csv(data.frame(sample = meta$sample, display = meta$display,
                     condition = as.character(meta$condition),
                     size_factor = unname(sizeFactors(dds))),
          snakemake@output[["size_factors"]], row.names = FALSE)
