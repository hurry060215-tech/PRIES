# Shared physical geometry (millimetres from the top left).
suppressPackageStartupMessages({library(grid); library(ggplot2);library(scales)})
source("scripts/theme_scop.R", encoding="UTF-8")
source("scripts/capped_axes.R",encoding="UTF-8")
txt=function(x,y,s,sz=7,co=ink,b=1,j="left",rot=0){
  grid.text(s,mm(x),top(y),just=c(j,"centre"),rot=rot,gp=gpar(fontfamily="Arial",col=if(length(co)==1&&co%in%c('white','#FFFFFF')) 'white' else ink,fontsize=sz,fontface=b,lineheight=1.04))
}
ct=function(x,y,s,sz=7,co=ink,b=1,rot=0)txt(x,y,s,sz,co,b,"centre",rot)
rt=function(x,y,s,sz=7,co=ink,b=1)txt(x,y,s,sz,co,b,"right")
headp=function(x,y,id,...){
 txt(x,y,id,10.8,ink,2)
}
# Marks encode the data. All text is dark apart from white lettering on ink.
# Dividers separate biological blocks, not every tile.
eff_colour=function(x,sat=1.5)ramp(x,sat,effect_palette)
hm_key=function(x,y,w,limit=1.5){
 gkey(x,y,w,effect_palette,c(-limit,0,limit),2.63,6.85)
}

ln=function(x,y,u,v,co=ink,lw=.66,lt=1,end="round")grid.segments(mm(x),top(y),mm(u),top(v),gp=gpar(col=co,lwd=lw,lty=lt,lineend=end))
arr=function(x,y,u,v,co=ink,lw=.84,len=1.25)arr_mm(x,y,u,v,co,lw,len)
rect=function(x,y,w,h,fill,col=NA,lw=.55)grid.rect(mm(x),top(y),mm(w),mm(h),just=c("left","top"),gp=gpar(col=col,fill=fill,lwd=lw))
pt=function(x,y,fill=blue,pch=21,sz=2.25,col=ink,lw=.63){
 n=max(length(x),length(y),length(fill),length(sz),length(pch))
 grid.points(mm(rep_len(x,n)),top(rep_len(y,n)),pch=rep_len(pch,n),size=mm(rep_len(sz,n)),gp=gpar(fill=fill,col=col,lwd=lw))
}
poly=function(x,y,fill,col=NA,lw=.65)grid.polygon(mm(x),top(y),gp=gpar(fill=fill,col=col,lwd=lw,linejoin='round'))
path=function(x,y,co=ink,lw=.7,lt=1)grid.lines(mm(x),top(y),gp=gpar(col=co,lwd=lw,lty=lt,linejoin='round',lineend='round'))
curve4=function(x,y,co=ink,lw=.85,arrow=FALSE,len=1.15,lt=1){
 s=seq(0,1,length.out=51); b=cbind((1-s)^3,3*(1-s)^2*s,3*(1-s)*s^2,s^3)
 grid.lines(mm(c(b%*%x)),top(c(b%*%y)),gp=gpar(col=co,fill=co,lwd=lw,lty=lt,lineend='round'),
  arrow=if(arrow) grid::arrow(type='closed',angle=24,length=mm(len)) else NULL)
}
txmap=function(a,b,p,q)function(z)p+(q-p)*(z-a)/(b-a)
tr=function(x,lim,to)txmap(lim[1],lim[2],to[1],to[2])(x)
sg=function(z)gsub("^-","\u2212",as.character(z))
pct=function(x,d=1)sprintf(paste0("%.",d,"f%%"),x)
sgf=function(x,d=2)sg(sprintf(paste0("%+.",d,"f"),x))
sw=function(x,y,label,color,shape=21,sz=6.7,diam=2.2,edge=ink){
 pt(x,y,color,shape,diam,edge,.54);txt(x+2.1,y,label,sz,ink)
}
gkey=function(x,y,w,col,labs,ht=2.35,sz=6.2){
 ramps=colorRampPalette(col,space='Lab')(100)
 rect(x+(0:99)*w/100,y-ht/2,w/100+.05,ht,ramps)
 rt(x-1,y,sg(labs[1]),sz);txt(x+w+1,y,sg(labs[length(labs)]),sz)
 if(length(labs)==3){ln(x+w/2,y-ht*.6,x+w/2,y+ht*.6,subink,.42)}
}
ramp=function(z,mid=1,pal=c("#166194","#7FBDD9","#F8FAFC","#F5AA83","#B4423E")){
  colorRampPalette(pal,space="Lab")(257)[1+round(128*(1+pmax(-1,pmin(1,z/mid))))]
}
rseq=function(z,m=1,pal=c("#F0F8FB","#ACDFEA","#46B5CB","#1A699B","#15365B")){
 colorRampPalette(pal,space='Lab')(256)[1+round(255*pmin(1,pmax(0,z/m)))]
}
keyline=function(x,y,t,co,sz=6.75){ln(x,y,x+3.45,y,co,1.65);txt(x+4.65,y,t,sz,co,2)}
vbr=function(x,y0,y1,col) {ln(x,y0,x,y1,col,1.5);ln(x,y0,x+.55,y0,col,.6);ln(x,y1,x+.55,y1,col,.6)}
light=function(col,frac=.33)rgb(t(col2rgb(col))/255*frac+1-frac)
# The 95% interval comes exclusively from the frozen comparison; IQR marks are explicitly separate.
qcross=function(x,y,width=1.2,col=ink){ln(x-width,y,x+width,y,col,.9);ln(x,y-width,x,y+width,col,.9)}
ball=function(x,y,z=blue,r=.85,edge=navy){
 dot_mm(x,y,r*1.18,alpha(z,.23));dot_mm(x,y,r,z,edge,.5)
 dot_mm(x-.27*r,y-.35*r,.24*r,alpha("white",.82))
}
# Exact-location points or deterministic packing perpendicular to the measured axis.
swarm=function(values,diam=1.2,maxw=3.1){
 out=rep(0,length(values));order1=order(values)
 for(i in seq_along(order1)){
  j=order1[i]; cand=c(0,as.vector(rbind(-1,1)%*%t(seq(.45,maxw,by=.45))))
  prior=order1[seq_len(i-1)]
  prior=prior[abs(values[prior]-values[j])<diam]
  if(length(prior)){
   mind=sapply(cand,function(a)min((out[prior]-a)^2+(values[prior]-values[j])^2))
   ok=which(mind>=diam^2)
   out[j]=cand[if(length(ok))ok[1] else which.max(mind)]
  }
 }
 out
}
stripden=function(v,lo,hi,bw='nrd0',n=140){
 k=density(v,bw=bw,from=lo,to=hi,n=n)
 data.frame(x=k$x,y=k$y/max(k$y))
}
readD=function(n)read.delim(file.path("source_data",paste0(n,".tsv")),check.names=FALSE,stringsAsFactors=FALSE,na.strings="NA")
# Angular order, centered endpoints and no random jitter.
label_lig=function(l){
 lut=c(TGFB1='TGF-β1',TNFA='TNF',IFNG='IFN-γ',IFNA='IFN-α',IFNB='IFN-β',IL1B='IL-1β',GMCSF='GM-CSF')
 ifelse(l %in% names(lut),lut[l],sub('^IL([0-9])','IL-\\1',l))
}
plate=function(id,h,fn,folder="figures",stage=FALSE){
 dir.create(folder,showWarnings=FALSE,recursive=TRUE)
 f=file.path(folder,id)
 for (type in if(stage) 'pdf' else c('pdf','svg','png')){
    path=paste0(f,'.',type)
    switch(type,pdf=cairo_pdf(path,width=178/25.4,height=h/25.4,family='Arial',bg='white'),
     svg=svglite::svglite(path,width=178/25.4,height=h/25.4,bg='white',system_fonts=list(sans='Arial')),
     png=ragg::agg_png(path,width=178,height=h,units='mm',res=600,background='white'))
    tryCatch({grid.newpage();pushViewport(viewport(gp=gpar(fontfamily='Arial')));fn();popViewport()},finally=dev.off())
 }
 message(id,"   178 x ",h," mm")
}
