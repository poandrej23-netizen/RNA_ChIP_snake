# Pair-local strict DESeq2: no shared size factors, dispersion or VST.
suppressPackageStartupMessages({
    library(DESeq2)
    library(IHW)
    library(apeglm)
})
control <- as.character(unlist(snakemake@params[["control_samples"]]))
treatment <- as.character(unlist(snakemake@params[["treatment_samples"]]))
samples <- c(control, treatment)
raw <- read.delim(snakemake@input[["counts"]], row.names=1, check.names=FALSE)
stopifnot(identical(colnames(raw), samples), !anyDuplicated(samples),
          length(control)>=2, length(treatment)>=2)
cts <- as.matrix(raw)
stopifnot(nrow(cts)>0, all(is.finite(cts)), all(cts>=0), all(cts==floor(cts)),
          all(cts<=.Machine$integer.max))
storage.mode(cts) <- "integer"
meta <- data.frame(row.names=samples,
    condition=factor(c(rep("control",length(control)),rep("treatment",length(treatment))),
                     levels=c("control","treatment")))
batch <- as.character(unlist(snakemake@params[["batch"]]))
model <- ~condition
if (length(batch)) {
    stopifnot(length(batch)==length(samples))
    meta$batch <- factor(batch)
    if (nlevels(meta$batch)>1L) model <- ~batch + condition
}
mm <- model.matrix(model,meta)
if (qr(mm)$rank<ncol(mm) || nrow(mm)<=ncol(mm)) stop("Confounded batch/condition design")
# Same strict filter and test as original deseq_strict.R.
keep <- rowSums(cts>=10L)>=min(length(control),length(treatment))
if (!any(keep)) stop("No genes passed strict prefilter")
dds <- DESeqDataSetFromMatrix(cts[keep,,drop=FALSE],meta,model)
dds <- DESeq(dds)
res <- results(dds, name="condition_treatment_vs_control", lfcThreshold=1,
               altHypothesis="greaterAbs", filterFun=ihw, alpha=0.01)
shrunk <- lfcShrink(dds, coef="condition_treatment_vs_control",type="apeglm",res=res)
norm <- counts(dds, normalized=TRUE)
ids <- sub("\\.[0-9]+$", "", rownames(cts))
if (anyDuplicated(ids)) stop("Duplicate version-stripped Ensembl IDs")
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

symbols <- unname(read_gtf_symbols(snakemake@input[["gtf"]])[ids])
if (all(is.na(symbols))) stop("No matched GTF symbols")
# Reinsert filtered genes as NA; never report them as zero or non-significant.
out <- data.frame(GeneID=rownames(cts), ENSEMBL=ids, SYMBOL=symbols,
                  filter_pass=keep, check.names=FALSE)
metrics <- c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")
for (m in metrics) {
    out[[m]] <- NA_real_
    out[[m]][keep] <- res[[m]]
}
out$log2FoldChange_shrunk <- NA_real_
out$lfcSE_shrunk <- NA_real_
out$log2FoldChange_shrunk[keep] <- shrunk$log2FoldChange
out$lfcSE_shrunk[keep] <- shrunk$lfcSE
out$status <- ifelse(keep,"Not_tested","Filtered")
tested <- keep & is.finite(out$padj) & is.finite(out$log2FoldChange_shrunk)
out$status[tested] <- "NS"
out$status[tested & out$padj<0.01 & out$log2FoldChange_shrunk>1] <- "Up"
out$status[tested & out$padj<0.01 & out$log2FoldChange_shrunk< -1] <- "Down"
for (s in samples) {
    out[[paste0("norm_",s)]] <- NA_real_
    out[[paste0("norm_",s)]][keep] <- norm[,s]
}
stopifnot(identical(rownames(res),rownames(cts)[keep]),
          identical(rownames(shrunk),rownames(cts)[keep]),
          identical(rownames(norm),rownames(cts)[keep]))
dir.create(dirname(snakemake@output[["table"]]), recursive=TRUE, showWarnings=FALSE)
write.csv(out,snakemake@output[["table"]],row.names=FALSE,na="",fileEncoding="UTF-8")
write.csv(data.frame(sample=samples,condition=as.character(meta$condition),
                     size_factor=unname(sizeFactors(dds))),
          snakemake@output[["factors"]],row.names=FALSE)
