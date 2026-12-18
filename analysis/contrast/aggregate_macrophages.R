# Aggregate only published, processed cytokine expression values from GSE168710.
# No controlled-access sequence data are required or accessed.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
folder <- args[[1]]
out <- args[[2]]
if (file.exists(out)) stop("Use a fresh output directory")
if (!requireNamespace("Matrix", quietly = TRUE)) stop("Matrix is needed")
read_double <- function(filename) {
    con <- gzcon(gzfile(file.path(folder, filename), "rb"))
    on.exit(close(con))
    readRDS(con)
}
meta <- read_double("GSE168710_QC_meta_stimulation.rds.gz")
x <- read_double("GSE168710_QC_normalized_exp.rds.gz")
keys <- sub("-1$", "", colnames(x))
stopifnot(inherits(x, "dgCMatrix"), nrow(meta) == 25823L, !anyDuplicated(meta$cell),
          !anyDuplicated(keys), setequal(keys, meta$cell), !anyDuplicated(rownames(x)))
meta <- meta[match(keys, meta$cell), , drop = FALSE]
stopifnot(identical(as.character(meta$cell), keys), all(diff(x@p) == meta$nGene),
          all(is.finite(x@x)), all(meta$nUMI > 0), !anyNA(meta$donor), !anyNA(meta$sample))
stopifnot(all(rowSums(table(meta$sample,meta$donor)>0)==1L),
          all(colSums(table(meta$sample,meta$donor)>0)==1L))
x@x <- expm1(x@x)
max_norm <- max(abs(Matrix::colSums(x)-10000))
stopifnot(max_norm < 1e-5)
arms <- c("Control"="V", "IFNg+"="IFNG", "TNFa+"="TNFA",
          "TNFa+ IFNg+"="Combined", "IL4+"="IL4", "IFNb+"="IFNB")
keep <- meta$stim %in% names(arms)
g <- factor(paste(meta$sample[keep], arms[as.character(meta$stim[keep])], sep = "|"))
stopifnot(nlevels(g)==24L)
# UMI-weighted normalized abundance, aggregated to sample by arm before scoring.
assembly <- Matrix::sparseMatrix(i=which(keep), j=as.integer(g), x=meta$nUMI[keep]/10000,
                                 dims=c(ncol(x),nlevels(g)))
totals <- as.matrix(x %*% assembly)
colnames(totals) <- levels(g)
max_roundoff <- max(abs(totals - round(totals)))
stopifnot(max_roundoff < 1e-5)
totals <- round(totals)
stopifnot(all(colSums(totals)==tapply(meta$nUMI[keep],g,sum)))
dir.create(out,recursive=TRUE)
con <- gzfile(file.path(out,"macrophage.tsv.gz"),"wt")
write.table(totals,con,sep="\t",quote=FALSE,col.names=NA)
close(con)
support <- data.frame(sample_arm=levels(g),cells=as.numeric(table(g)),umis=colSums(totals))
write.table(support,file.path(out,"support.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
checks <- data.frame(checked_cells=ncol(x),used_cells=sum(keep),n_genes=nrow(x),
                     max_normalization_error=max_norm,max_count_error=max_roundoff)
write.table(checks,file.path(out,"checks.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(checks)
