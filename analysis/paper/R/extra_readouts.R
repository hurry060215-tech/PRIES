# v8. All numbers are existing results or paired summaries. No refits.
# Fixed single-direction projection, conditional on the original evaluation responses.
axis_fixed <- function(){
  d <- read_panel_tsv("Fig1d_4470.tsv")
  d <- d[d$axis=="Fig1" & d$method=="Fixed",]
  z <- read_panel_tsv("F1c_g_summary.tsv")
  z <- z[z$baseline=="zero",]
  z <- z[match(paste0("omit_",d$omitted),z$direction),]
  stopifnot(nrow(d)==2,max(abs(d$observed_MSE-z$fixed))<1e-11,
            max(abs(d$zero-z$control))<1e-11)
  d$fixed_pc <- 100*(1-d$observed_MSE/d$zero)
  d$oracle_pc <- 100*(1-d$perpendicular/d$zero)
  d$pos <- c(2,1)
  ggplot(d) +
    geom_rect(aes(xmin=0,xmax=oracle_pc,ymin=pos-0.28,ymax=pos+0.28),fill="#DCE9F1",colour=NA)+
    geom_rect(aes(xmin=0,xmax=fixed_pc,ymin=pos-0.22,ymax=pos+0.22,fill=omitted),colour=NA)+
    geom_point(aes(x=oracle_pc,y=pos),shape=23,size=2.3,stroke=.52,fill="white",colour=PAL$ink)+
    geom_text(aes(x=oracle_pc+2.0,y=pos,label=sprintf("%.1f / %.1f%%",fixed_pc,oracle_pc)),hjust=0,size=2.05,fontface="bold",family="Arial",colour=PAL$ink)+
    annotate("point",x=34.5,y=1.0,shape=23,size=2.0,stroke=.48,fill="white",colour=PAL$ink)+
    annotate("text",x=36.8,y=1.0,label="Projection bound",hjust=0,size=1.85,family="Arial",colour=PAL$mid)+
    scale_fill_manual(values=c(IL13=PAL$il13,IL17A=PAL$il17))+
    scale_y_continuous(breaks=c(1,2),labels=c("IL-17A","IL-13"),limits=c(.45,2.55),expand=c(0,0))+
    scale_x_continuous(limits=c(0,58),breaks=c(0,15,30,45),expand=c(0,0))+
    coord_cartesian(clip="off")+
    labs(x="MSE reduction (%) \u2191",y=NULL)+theme_pries()+
    theme(plot.margin=margin(1.4,3.5,1.4,1.6,unit="mm"),axis.title.x=element_text(size=7.0))
}

# Paired query status in the original LOSO cohort. Credits are binary for this pair.
loso_ranking <- function(){
  x <- read_panel_tsv("Fig2h_LOSO.tsv")
  stopifnot(nrow(x)==736, !anyDuplicated(x$unit), length(unique(x$cluster))==599,
            all(c(x$top1_ind,x$top1_pries) %in% c(0,1)))
  x$gain <- x$mse_ind-x$mse_pries
  stopifnot(all(x$gain>0))
  x$category <- factor(paste0(x$top1_ind,x$top1_pries),levels=c("10","00","11","01"),
                      labels=c("Top-1 lost","Both incorrect","Both correct","Top-1 gained"))
  x$y <- as.numeric(x$category)+ave(x$gain,x$category,FUN=function(v)det_offset(v,.24))
  med <- aggregate(gain~category,x,median)
  q25 <- aggregate(gain~category,x,quantile,probs=0.25)
  q75 <- aggregate(gain~category,x,quantile,probs=0.75)
  iqr <- data.frame(category=med$category, y=as.numeric(med$category),
                    q25=q25$gain, med=med$gain, q75=q75$gain)
  fill_lt <- c("Top-1 lost"=PAL$loss_lt,"Both incorrect"=PAL$indep_lt,"Both correct"=PAL$pries_lt,"Top-1 gained"=PAL$nnls_lt)
  ggplot(x,aes(gain,y))+
    geom_rect(data=iqr,aes(xmin=q25,xmax=q75,ymin=y-0.30,ymax=y+0.30,fill=category),
              inherit.aes=FALSE,alpha=0.78,colour=NA)+
    geom_point(aes(colour=category),size=.95,alpha=.62,shape=16)+
    geom_point(data=iqr,aes(x=med,y=y),inherit.aes=FALSE,size=2.2,shape=23,stroke=.52,fill="white",colour=PAL$ink)+
    scale_fill_manual(values=fill_lt)+
    scale_colour_manual(values=c("Top-1 lost"=PAL$loss,"Both incorrect"=PAL$muted,"Both correct"=PAL$pries,"Top-1 gained"=PAL$nnls_dk))+
    scale_y_continuous(breaks=1:4,labels=sprintf("%s (%d)", levels(x$category),as.integer(table(x$category))),
                     limits=c(.45,4.55),expand=c(0,0))+
    scale_x_log10(breaks=c(.0001,.001,.01,.1,1),labels=expression(10^-4,10^-3,10^-2,10^-1,1))+
    labs(x="MSE gain over independent fitting (log scale)",y=NULL)+
    theme_pries()+theme(plot.margin=margin(1.0,2.2,1.2,1.6,unit="mm"),axis.text.y=element_text(size=6.3))
}

omission_by_arm <- function(){
  df <- read_panel_tsv("F3a_donors.tsv")
  a <- subset(df,metric=="mse" & endpoint=="omission" & method_id=="Ridge")
  b <- subset(df,metric=="mse" & endpoint=="omission" & method_id=="Indep_Q_sum")
  nms <- c("display_id","contrast","score")
  d <- merge(a[nms],b[nms],by=c("display_id","contrast"),suffixes=c("_pries","_ind"))
  d$diff <- (d$score_pries-d$score_ind)*1000
  k <- c("omit_IL13","omit_IL17A","mean_two")
  d$contrast <- factor(d$contrast,levels=k)
  s <- subset(read_panel_tsv("F3a_paired.tsv"),metric=="mse" & baseline=="Indep_Q_sum" & contrast%in%k)
  s <- s[match(k,s$contrast),]
  stopifnot(nrow(d)==66,all(table(d$display_id,d$contrast)==1),
            max(abs(tapply(d$diff,d$contrast,mean)-s$estimate*1000))<1e-10)
  d$x <- as.numeric(d$contrast)+ave(d$diff,d$contrast,FUN=function(v)det_offset(v,.15))
  ggplot(d,aes(x=contrast,y=diff,fill=contrast))+
    geom_hline(yintercept=0,colour=PAL$mid,linewidth=.32,linetype="dashed")+
    geom_violin(colour=NA,width=0.72,alpha=0.82,trim=TRUE)+
    geom_point(aes(x=x,colour=contrast),alpha=.84,size=1.42,shape=16)+
    geom_segment(data=s,aes(x=1:3,xend=1:3,y=lo95*1000,yend=hi95*1000),inherit.aes=FALSE,
                 colour=PAL$ink,linewidth=.70,lineend="round")+
    geom_point(data=s,aes(x=1:3,y=estimate*1000),inherit.aes=FALSE,shape=23,size=2.2,fill="white",colour=PAL$ink,stroke=.50)+
    annotate("text",x=0.52,y=4.1,label="PRIES \u2212 Indep. (NN)",hjust=0,vjust=1,size=1.80,fontface="bold",colour=PAL$mid,family="Arial")+
    scale_fill_manual(values=c(omit_IL13=PAL$il13_lt,omit_IL17A=PAL$il17_lt,mean_two=PAL$pries_lt))+
    scale_colour_manual(values=c(omit_IL13=PAL$il13,omit_IL17A=PAL$il17,mean_two=PAL$pries))+
    scale_x_discrete(labels=c("IL-13","IL-17A","Mean"))+
    scale_y_continuous(limits=c(-2.6,4.2),breaks=c(-2,-1,0,1,2,3))+
    labs(x="Omitted stimulus",y=expression(Delta*"MSE ("*10^-3*")"))+
    theme_pries()+theme(plot.margin=margin(1.2,1.6,1.2,1.6,unit="mm"))
}

state_folds <- function(){
 d <- read_panel_tsv("F4b_state_profiles.tsv")
 d$cell <- factor(d$cell,levels=c("BMMC","BMB"))
 d$x <- as.numeric(d$cell)+(d$fold-2)*.14
 d$y <- 100*d$sign_top20
 m <- aggregate(y~cell,d,mean)
 m$x <- 1:2
 ggplot(d,aes(x,y))+
    geom_point(aes(colour=cell,shape=factor(fold)),size=2.15)+
    geom_segment(data=m,aes(x=x-.30,xend=x+.30,y=y,yend=y),inherit.aes=FALSE,linewidth=.62,colour=PAL$ink)+
    geom_text(data=m,aes(x=x,y=103.5,label=sprintf("%.1f%%",y)),inherit.aes=FALSE,size=2.15,family="Arial",colour=PAL$ink,fontface="bold")+
    scale_shape_manual(values=c(16,17,15))+
    scale_colour_manual(values=c(BMMC=PAL$pries_dk,BMB=PAL$indep_nn_dk))+
    scale_x_continuous(breaks=1:2,labels=c("BMMC","BMB"),limits=c(.45,2.55))+
    scale_y_continuous(limits=c(65,107),breaks=c(70,80,90,100),expand=c(0,0))+
    labs(x=NULL,y="Top 20% sign match (%)")+theme_pries()+
    theme(axis.text.x=element_text(size=6.8),plot.margin=margin(1.2,1.6,1.2,1.2,unit="mm"))
}

# Additive, symmetric accounting. Display both blocks together and their sizes.
build_s2f <- function(){
  z <- read_panel_tsv("FigS2f_group_accounting.tsv")
  stopifnot(nrow(z)==4, all(abs(tapply(z$fraction,z$cohort,sum)-1)<1e-10))
  ggplot(z,aes(y=y))+
    geom_col(aes(x=fraction*100,fill=block),orientation="y",width=.58)+
    geom_text(aes(x=fraction*100+2,label=sprintf("%.5f",mse)),hjust=0,size=2.35,colour=PAL$ink,family="Arial")+
    scale_fill_manual(values=c(Applied=PAL$fixed,Other=PAL$outside))+
    scale_y_continuous(breaks=z$y,labels=paste(z$cohort,z$label,sep="  "),expand=expansion(add=.6))+
    scale_x_continuous(limits=c(0,118),breaks=c(0,25,50,75,100),expand=c(0,0))+
    labs(x="Share of prediction MSE gain (%)",y=NULL,tag="f")+theme_pries()
}

build_s4e <- function() {
  d <- read_panel_tsv("S4_references.tsv")
  d$facet <- paste(d$dataset,d$endpoint,sep=".")
  lev <- c("GSE123603.combined_response","GSE146374.combined_response","GSE146374.conditional_omission","GSE46903.paired_IL4","GSE46903.IL4_increment")
  d$facet <- factor(d$facet,levels=lev,labels=c("GSE123603\nCombined","GSE146374\nCombined","GSE146374\nOmission","GSE46903\nIL-4","GSE46903\nIL-4 increment"))
  d$ref <- factor(d$reference,levels=c("matched","study_pool","fibroblast"),labels=c("Source","Pooled","Fib."))
  stopifnot(!anyNA(d$facet),!anyNA(d$ref),!anyDuplicated(d[c("facet","ref","point_id")]))
  ggplot(d,aes(ref,mse))+
    geom_line(aes(group=point_id),linewidth=.29,colour="#C2D2DE")+
    geom_point(aes(colour=ref),size=1.42,alpha=.86)+
    stat_summary(fun=mean,shape=23,geom="point",size=2,stroke=.5,fill="white",colour=PAL$ink)+
    scale_colour_manual(values=c(PAL$fixed,PAL$pries,PAL$lasso))+
    facet_wrap(~facet,nrow=1,scales="free")+
    labs(x=NULL,y="Held-out MSE",tag="e")+theme_pries()+
    theme(strip.text=element_text(size=6.6,face="plain",hjust=.5),panel.spacing.x=unit(2.1,"mm"),axis.text.x=element_text(size=6.2,angle=45,hjust=1))
}
