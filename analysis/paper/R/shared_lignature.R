# Complete imported Lignature scorer functions on the common inference genes.
suppressPackageStartupMessages({library(dplyr);library(glmnet);library(stringr)})
vendor <- file.path(commandArgs(trailingOnly=TRUE)[1],"R")
source(file.path(vendor,"getLcomb.R"))
source(file.path(vendor,"getSigScore.R"))
meta <- read.delim("query_axis.tsv",check.names=FALSE)
genes <- read.delim("inference_axis.tsv",check.names=FALSE)$symbol
lig <- read.delim("ligand_axis.tsv",check.names=FALSE)
readmat <- function(n,k)matrix(readBin(n,what="double",size=8,endian="little",n=length(genes)*k),nrow=length(genes))
Y <- readmat("query.bin",nrow(meta))
sums <- readmat("sums.bin",nrow(lig))
stopifnot(all(dim(Y)==c(4039,736)),all(dim(sums)==c(4039,23)),length(unique(meta$study))==599)
one <- function(i){
  group <- which(meta$study==meta$study[i])
  x <- sums
  n <- lig$n
  for (j in group){
    k <- match(meta$ligand[j],lig$ligand)
    x[,k] <- x[,k]-Y[,j]
    n[k] <- n[k]-1L
  }
  stopifnot(all(n>0))
  x <- sweep(x,2,n,"/")
  sigs <- setNames(lapply(seq_len(ncol(x)),function(k)list(lfc=setNames(x[,k],genes),padj=numeric(0),sigL=lig$ligand[k])),lig$ligand)
  query <- list(lfc=setNames(Y[,i],genes),padj=numeric(0))
  groups <- setNames(as.list(lig$ligand),lig$ligand)
  call_score <- function(algo){
    set.seed(20261209L+i-1L)
    invisible(capture.output(v <- getLcomb(sigs,query,groups,lig$ligand,whichsig="lfc",combmethod=algo)))
    v$Lscores[lig$ligand]
  }
  scores <- rbind(Pearson=getSigScore(sigs,query)$score[lig$ligand],Ridge=call_score("ridge"),LASSO=call_score("lasso"))
  stopifnot(all(is.finite(scores)))
  data.frame(unit_id=meta$unit_id[i],method=rownames(scores),scores,check.names=FALSE)
}
cl <- parallel::makeCluster(4)
parallel::clusterEvalQ(cl,{suppressPackageStartupMessages({library(dplyr);library(glmnet);library(stringr)});1L})
parallel::clusterExport(cl,c("Y","sums","meta","lig","genes","getLcomb","getSigScore","one","mymetric"))
for (idx in split(seq_len(nrow(meta)),ceiling(seq_len(nrow(meta))/32))) {
  dest <- sprintf("lig_%03d.tsv",idx[1])
  values <- parallel::parLapply(cl,idx,one)
  write.table(do.call(rbind,values),file=dest,row.names=FALSE,quote=FALSE,sep="\t")
  cat("done",tail(idx,1),"\n");flush.console()
}
parallel::stopCluster(cl)
final <- do.call(rbind,lapply(list.files(".",pattern="^lig_.*tsv$",full.names=TRUE),read.delim,check.names=FALSE))
stopifnot(nrow(final)==3*nrow(meta),!anyDuplicated(final[c("unit_id","method")]))
write.table(final,"shared_Lignature_scores.tsv",row.names=FALSE,quote=FALSE,sep="\t")
print(sessionInfo())
