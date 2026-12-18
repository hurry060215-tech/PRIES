# Read the pinned LignatureData bundle from a local cache.
# Only processed, named log-fold-change vectors from GSE202186 enter this check.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
folder <- args[[1]]
lock <- read.delim(args[[2]],check.names=FALSE)
out <- args[[3]]
if (file.exists(out)) stop("Use a new output directory")
dir.create(out,recursive=TRUE)
env <- new.env()
stopifnot(identical(load(file.path(folder,"data_sigmeta.RData"),envir=env),"sigmeta"))
meta <- env$sigmeta
alias <- c(TNF="TNFA", IFNB1="IFNB", CSF2="GMCSF")
name <- meta$Ligand
name[name %in% names(alias)] <- alias[name[name %in% names(alias)]]
meta$target <- name
m <- meta[meta$Project=="ImmDic" & meta$Organism=="Mus musculus" &
          meta$dataAcc=="GSE202186" & name %in% lock$ligand,]
stopifnot(nrow(m)==282L, !anyDuplicated(m$sig_id), !anyDuplicated(paste(m$target,m$Celltype.cellline)))
write.table(m[,c("sig_id","Ligand","target","Organism","Celltype.cellline","Project","dataAcc")],
            file.path(out,"immune_units.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
senv <- new.env()
keys <- load(file.path(folder,"data_siglist.RData"),envir=senv)
stopifnot(length(keys)==1L)
sigs <- senv[[keys]][m$sig_id]
rm(senv)
invisible(gc())
cat("Signatures",length(sigs),"\n")
print(names(sigs[[1]]))
lfc <- lapply(sigs,function(s) s$lfc)
stopifnot(all(vapply(lfc,function(v) is.numeric(v) && !is.null(names(v)),logical(1))))
print(head(names(lfc[[1]])))
unique_ids <- unique(unlist(lapply(lfc,names),use.names=FALSE))
cat("gene axis",length(unique_ids),"\n")
mat <- vapply(lfc,function(v) {
  v <- v[is.finite(v) & !is.na(names(v)) & nzchar(names(v))]
  if (anyDuplicated(names(v))) v <- tapply(v,names(v),mean)
  as.numeric(v[match(unique_ids,names(v))])
},numeric(length(unique_ids)))
cat("shape",dim(mat)," per-query coverage range",range(colSums(is.finite(mat))),"\n")
rownames(mat) <- unique_ids
colnames(mat) <- m$sig_id
con <- gzfile(file.path(out,"immune_lfc.tsv.gz"),"wt")
write.table(mat,con,sep="\t",quote=FALSE,col.names=NA)
close(con)
