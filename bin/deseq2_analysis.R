#!/usr/bin/env Rscript
# ============================================================
# Script DESeq2 para análisis de expresión diferencial
# RNA-Seq TNBC vs tejido mamario normal — GSE58135
# Análisis de Datos Ómicos, Máster en Bioinformática (UMU)
# ============================================================

suppressPackageStartupMessages({
    library(DESeq2)
    library(optparse)
})

option_list <- list(
    make_option("--counts",    type="character", help="Tabla de conteos featureCounts"),
    make_option("--coldata",   type="character", help="CSV con metadatos de muestras"),
    make_option("--condition", type="character", default="tumor",  help="Condición de interés"),
    make_option("--reference", type="character", default="normal", help="Condición de referencia"),
    make_option("--fdr",       type="numeric",   default=0.05,     help="Umbral FDR"),
    make_option("--lfc",       type="numeric",   default=1,        help="Umbral |log2FC|"),
    make_option("--outdir",    type="character", default=".",      help="Directorio de salida")
)
opt <- parse_args(OptionParser(option_list=option_list))

# ---- Cargar datos ------------------------------------------
raw        <- read.table(opt$counts, header=TRUE, sep="\t", comment.char="#")
counts_mat <- as.matrix(raw[, 7:ncol(raw)])
rownames(counts_mat) <- raw$Geneid
colnames(counts_mat) <- sub(".*/(SRR[0-9]+).*", "\\1", colnames(counts_mat))

coldata           <- read.csv(opt$coldata, row.names=1)
coldata$condition <- factor(coldata$condition,
                             levels=c(opt$reference, opt$condition))
counts_mat        <- counts_mat[, rownames(coldata)]

# ---- DESeq2 ------------------------------------------------
dds <- DESeqDataSetFromMatrix(countData=counts_mat,
                               colData=coldata,
                               design=~condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds,
               contrast=c("condition", opt$condition, opt$reference),
               alpha=opt$fdr)
res <- lfcShrink(dds,
                 contrast=c("condition", opt$condition, opt$reference),
                 res=res, type="ashr")

# ---- Guardar resultados ------------------------------------
res_df <- as.data.frame(res)
res_df <- res_df[order(res_df$padj, na.last=TRUE), ]
write.table(res_df,
            file=file.path(opt$outdir, "DESeq2_results.txt"),
            sep="\t", quote=FALSE, col.names=NA)

degs <- subset(res_df, padj < opt$fdr & abs(log2FoldChange) > opt$lfc)
cat(sprintf("\nTotal DEGs (FDR < %.2f, |log2FC| > %.1f): %d\n",
            opt$fdr, opt$lfc, nrow(degs)))
cat(sprintf("  Sobreexpresados en %s: %d\n",
            opt$condition, sum(degs$log2FoldChange > 0)))
cat(sprintf("  Infraexpresados en %s: %d\n",
            opt$condition, sum(degs$log2FoldChange < 0)))

# ---- Gráficos QC -------------------------------------------
pdf(file.path(opt$outdir, "DESeq2_QC_plots.pdf"))
vsd <- vst(dds, blind=FALSE)
plotPCA(vsd, intgroup="condition") |> print()
plotMA(res, main="MA-plot: tumor vs normal", ylim=c(-10,10))
plotDispEsts(dds, main="Dispersion estimates")
hist(res$pvalue[res$baseMean > 1], breaks=40,
     col="steelblue", border="white",
     main="Histogram of p-values (tumor vs normal)", xlab="p-value")
dev.off()

cat("\nCompletado. Resultados en:", opt$outdir, "\n")
