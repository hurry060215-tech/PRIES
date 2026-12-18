# Lignature routines from the verified original software revision.
# Reference signatures are individual study-ligand units, not the native catalogue.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
source_dir <- args[[1]]
inputs <- args[[2]]
out <- args[[3]]
part <- as.integer(args[[4]])
nparts <- as.integer(args[[5]])
suppressPackageStartupMessages({
  library(stringr)
  library(dplyr)
  library(glmnet)
})
for(file in c("getSigScore.R","getLScore.R","getLcomb.R")) {
  source(file.path(source_dir,file))
}
meta <- read.delim(file.path(inputs,"units.tsv"),check.names=FALSE)
genes <- read.delim(file.path(inputs,"genes.tsv"),check.names=FALSE)$gene
lig <- read.delim(file.path(inputs,"ligands.tsv"),check.names=FALSE)$ligand
stopifnot(length(genes)==4039L, nrow(meta)==736L, length(lig)==23L, length(unique(meta$study))==599L)
raw <- readBin(file.path(inputs,"only_i.bin"),what="double",size=8,endian="little",
              n=length(genes)*nrow(meta))
stopifnot(length(raw)==length(genes)*nrow(meta),all(is.finite(raw)))
Y <- matrix(raw,nrow=length(genes))
rm(raw)
ids <- sprintf("unit%04d",seq_len(nrow(meta)))
stopifnot(identical(make.names(ids),ids))
ref <- setNames(lapply(seq_len(nrow(meta)),function(j) {
  list(lfc=setNames(Y[,j],genes),padj=numeric(),sigL=meta$ligand[j])
}),ids)
if(part==1L) writeLines(capture.output(sessionInfo()),file.path(out,"R_session.txt"))
run_one <- function(i){
  keep <- which(meta$study != meta$study[i])
  stopifnot(length(keep)>0L, !any(meta$study[keep]==meta$study[i]))
  labels <- meta$ligand[keep]
  groups <- setNames(lapply(lig,function(k) ids[keep[labels==k]]),lig)
  stopifnot(all(lengths(groups)>0),sum(lengths(groups))==length(keep))
  signatures <- ref[keep]
  query <- list(lfc=setNames(Y[,i],genes),padj=numeric())
  invisible(capture.output(correlations <- getSigScore(signatures,query,whichsig="lfc",method="cor.pearson")))
  aggregate <- getLScore(groups,data.frame(L=lig),correlations)
  stopifnot(all(is.finite(correlations$score)),!any(aggregate[lig,"sig_max"]=="none"))
  score <- function(method){
    set.seed(20261209L+i-1L)
    invisible(capture.output(x <- getLcomb(signatures,query,groups,lig,whichsig="lfc",combmethod=method)))
    stopifnot(identical(as.integer(lengths(x$sigscores)),as.integer(lengths(groups))))
    x$Lscores[lig]
  }
  mat <- rbind(Pearson_mean=aggregate[lig,"mean"],
               Pearson_median=aggregate[lig,"median"],
               Pearson_max=aggregate[lig,"max"],Ridge_max=score("ridge"),LASSO_max=score("lasso"))
  stopifnot(all(is.finite(mat)),ncol(mat)==length(lig))
  colnames(mat)<-lig
  data.frame(unit_id=meta$unit[i],study=meta$study[i],target=meta$ligand[i],
             n_reference=length(keep),method=rownames(mat),mat,check.names=FALSE)
}
for(i in seq.int(part,nrow(meta),by=nparts)){
  dest <- file.path(out,"per_query",sprintf("scores_%04d.tsv",i))
  if(file.exists(dest)) stop("Output collision")
  scores <- run_one(i)
  write.table(scores,dest,sep="\t",quote=FALSE,row.names=FALSE)
  if((i-part)%%(5L*nparts)==0L) {
    cat("completed",i,"\n")
    flush.console()
    invisible(gc())
  }
}
