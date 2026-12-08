library(DESeq2)
library(clusterProfiler)
library(enrichplot)
library(dplyr)
library(ggplot2)
library(org.Hs.eg.db)
library(FactoMineR)
library(factoextra)

control_samples   <- as.character(unlist(snakemake@params[["control_samples"]]))
treatment_samples <- as.character(unlist(snakemake@params[["treatment_samples"]]))
control_name      <- snakemake@params[["control_name"]]
treatment_name    <- snakemake@params[["treatment_name"]]
comparison_name   <- snakemake@wildcards[["comparison"]]
padj_cutoff       <- snakemake@params[["padj"]]
log2fc_cutoff     <- snakemake@params[["log2fc"]]

message(sprintf("=== DESeq2 analysis: %s vs %s ===", treatment_name, control_name))

counts_data <- read.table(snakemake@input[["counts"]],
                          header = TRUE, row.names = 1,
                          sep = "\t", check.names = FALSE)

samples_to_use <- c(control_samples, treatment_samples)
stopifnot(!anyDuplicated(samples_to_use), all(samples_to_use %in% colnames(counts_data)))
counts_filtered <- counts_data[, samples_to_use, drop = FALSE]

condition <- factor(c(rep(control_name, length(control_samples)),
                      rep(treatment_name, length(treatment_samples))),
                    levels = c(control_name, treatment_name))
colData <- data.frame(row.names = samples_to_use, condition = condition)

# Optional batch adjustment; no batch column retains the original design.
batch <- as.character(unlist(snakemake@params[["batch"]]))
model <- ~ condition
if (length(batch) > 0) {
    stopifnot(length(batch) == length(samples_to_use))
    colData$batch <- factor(batch)
    if (nlevels(colData$batch) > 1) model <- ~ batch + condition
}
mm <- model.matrix(model, colData)
if (qr(mm)$rank < ncol(mm) || nrow(mm) <= ncol(mm)) {
    stop("Batch/condition design is confounded or lacks residual degrees of freedom")
}

dds <- DESeqDataSetFromMatrix(countData = counts_filtered,
                              colData   = colData,
                              design    = model)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", treatment_name, control_name))

norm_counts <- counts(dds, normalized = TRUE)
colnames(norm_counts) <- paste0("norm_", colnames(norm_counts))

res_df <- cbind(as.data.frame(res), norm_counts)
res_df$ensembl_id <- gsub("\\.\\d+$", "", rownames(res_df))

write.csv(res_df, snakemake@output[["res_annotated"]], row.names = FALSE)

norm_counts_df <- as.data.frame(norm_counts)
norm_counts_df$ensembl_id <- gsub("\\.\\d+$", "", rownames(norm_counts_df))
write.csv(norm_counts_df, snakemake@output[["norm_counts"]], row.names = FALSE)
message("Normalized counts saved")

message("Generating PCA plot...")

pca_data <- t(norm_counts)
pca_data_log <- log2(pca_data + 1)


pca_data_log <- pca_data_log[, apply(pca_data_log, 2, var) > 0]


pca_res <- PCA(pca_data_log, scale.unit = TRUE, ncp = 5, graph = FALSE)


pdf(snakemake@output[["pca_plot"]], width = 10, height = 8)
print(fviz_pca_ind(pca_res,
             geom.ind = "point",
             col.ind = colData$condition,
             palette = c("#2196F3", "#F44336"),
             addEllipses = FALSE,
             mean.point = FALSE,
             label = "all",
             legend.title = "Group",
             title = sprintf("PCA: %s vs %s", treatment_name, control_name),
             repel = TRUE))
dev.off()
message("PCA plot saved")

background_genes <- unique(res_df$ensembl_id)

up_genes <- res_df %>%
    filter(!is.na(padj),
           padj < padj_cutoff,
           log2FoldChange > log2fc_cutoff) %>%
    pull(ensembl_id) %>%
    unique()

down_genes <- res_df %>%
    filter(!is.na(padj),
           padj < padj_cutoff,
           log2FoldChange < -log2fc_cutoff) %>%
    pull(ensembl_id) %>%
    unique()

message(sprintf("Up-regulated genes: %d", length(up_genes)))
message(sprintf("Down-regulated genes: %d", length(down_genes)))


run_and_save_go <- function(genes, direction, output_csv, output_pdf) {
    if (length(genes) == 0) {
        message(sprintf("No significant %s genes. Skipping GO.", direction))
        write.csv(data.frame(), output_csv, row.names = FALSE)
        pdf(output_pdf)
        plot.new()
        text(0.5, 0.5, sprintf("No significant %s genes for GO", direction),
             cex = 1.2, col = "gray40")
        dev.off()
        return(invisible(NULL))
    }

    message(sprintf("Running GO enrichment for %s genes...", direction))
    ego <- enrichGO(gene          = genes,
                    universe      = background_genes,
                    OrgDb         = org.Hs.eg.db,
                    keyType       = "ENSEMBL",
                    ont           = "ALL",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05,
                    qvalueCutoff  = 0.2,
                    readable      = FALSE)

    ego_df <- if (is.null(ego)) data.frame() else as.data.frame(ego)
    write.csv(ego_df, output_csv, row.names = FALSE)

    if (nrow(ego_df) > 0) {
        title_text <- sprintf("GO: %s in %s vs %s", direction, treatment_name, control_name)
        p <- dotplot(ego, showCategory = 10, title = title_text)
        ggsave(filename = output_pdf, plot = p, device = "pdf",
               width = 8, height = 10, units = "in", dpi = 300)
    } else {
        pdf(output_pdf)
        plot.new()
        text(0.5, 0.5, "No significant GO terms found",
             cex = 1.2, col = "gray40")
        dev.off()
    }
}

run_and_save_go(up_genes,   "Upregulated",
                snakemake@output[["go_up"]],   snakemake@output[["plot_up"]])
run_and_save_go(down_genes, "Downregulated",
                snakemake@output[["go_down"]], snakemake@output[["plot_down"]])


