if(.Platform$OS.type=="windows")invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
args=commandArgs(trailingOnly=TRUE)
if(length(args)==0)args=as.character(1:4)
src=normalizePath(sub("^--file=","",grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)[1]))
setwd(dirname(dirname(src)))
source('scripts/style.R',encoding='UTF-8')
message("theme_capped: ",capped_origin19,". thisplot ",if(has_tp) as.character(packageVersion("thisplot")) else "vendored theme",", ggplot2 ",packageVersion("ggplot2"))
source('scripts/bio.R' ,encoding='UTF-8')
trial=('trial'%in%args)
for(i in 1:4){
 if(!as.character(i)%in%args)next
 source(paste0('scripts/fig',i,'.R'),encoding='UTF-8')
 height=c(178,187,188,173)[i]
 plate(paste0("Figure",i),height,get(paste0("f",i)),stage=trial)
}

if("S1"%in%args||all(as.character(1:4)%in%args)){
  source("scripts/figS1_airway.R",encoding="UTF-8")
  plate("FigureS1",57,airway_training,stage=trial)
}
if("S2"%in%args||all(as.character(1:4)%in%args)){
  source("scripts/figS2.R",encoding="UTF-8")
  plate("FigureS2",80,supp2,stage=trial)
}

if("1"%in%args ||"1a"%in%args) {
 if(!exists("draw_framework"))source("scripts/fig1.R",encoding="UTF-8")
 plate("Figure1a",69,draw_framework,stage=trial)
}
