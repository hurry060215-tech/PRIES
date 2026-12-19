# External, study-specific contrasts. A profile pair has a position and a shape
# by *direction*, distinct from the stimulus colours in the ASMC illustration.
smallcell=function(x,y,k){
 p=seq(0,2*pi,length.out=101);s=cos(p);v=sin(p)
 co=c(blue,rose,sea,orange,mint,lilac)[k]
 if(k%in%c(1,3)){
   u=3.1*s;h=v*(1.4-.48*s*s)+.45*sin(2*p)-.55*s
   if(k==3){u=u*(1+.32*cos(5*p));h=h*(1+.48*cos(5*p))}
   poly(x+u,y+h,light(co,.32),subink,.55);oval(x,y,2.15,1.2,co,ink,.34,20)
 }else if(k%in%c(2,4,5)){
   for(i in 1:3){a=x+c(-1.35,1.3,-.12)[i];b=y+c(-.7,-.61,1)[i]
     th=seq(0,2*pi,length.out=7)
     poly(a+1.47*cos(th),b+1.16*sin(th),light(co,.26),subink,.49)
     oval(a,b,1.19,1,co)
   }
 }else{
  z=2.05+.28*sin(7*p)+.22*cos(4*p)
  poly(x+z*s*1.14,y+z*v,light(co,.30),subink,.62)
  oval(x-.26,y+.2,2.1,1.46,purple,NA,.3,-20)
  for(j in c(0,1,2))dot_mm(x+.91-j*.33,y-.37-j*.44,.26,sea)
 }
}
systems4=function(){
 headp(.45,3,"a")
 rect(60.1,2.25,3.8,1.71,blue);txt(64.69,3.1,"Omit A",6.55)
 rect(76.1,2.25,3.8,1.71,orange);txt(80.69,3.1,"Omit B",6.55)
 sw(94,3.1,"Overall",ink,23,6.6,2.6,ink)
 t=readD("F4_panels")
 t=t[match(c("GSE232168","GSE315599","GSE77814","GSE69639","GSE255828","GSE168710"),t$panel),]
 names=c("Endothelium","Skin cultures","Marrow stroma","HT-29","Keratinocytes","Macrophages")
 ys=seq(13.2,40.2,5.4);X=txmap(-21.4,51.4,56.7,104.8)
 rect(.84,6.0,113.64,4.25,strip19)
 txt(9.8,8.08,"System",6.77);ct(36.3,8.08,"A",6.76)
 ct(48.85,8.08,"B",6.76)
 ct(79.4,8.08,"MSE reduction (%)",6.79)
 rt(114.1,8.08,"Overall",6.67)
 for(i in 1:6){
  j=ys[i]
  if(i<6)ln(.84,j+2.7,114.48,j+2.7,grid19,.53)
  smallcell(4.8,j,i)
 }
 at=seq(-20,50,10)
 gx(X(at),10.66,42.75,.58)
 txt(9.8,ys,names,6.78);ct(36.3,ys,label_lig(t$A),6.68,navy)
 ct(48.85,ys,label_lig(t$B),6.68,tawny)

 for(j in 1:2){
   v=if(j==1)t$gainA else t$gainB
   rect(pmin(X(0),X(v)),ys+if(j==1)-1.83 else .19,abs(X(v)-X(0)),1.64,c(blue,orange)[j])
 }
 ln(X(0),10.5,X(0),42.85,subink,.56)
 pt(X(t$gain),ys,ink,23,2.40,"white",.78)
 rt(114.1,ys,sgf(t$gain,1),6.9,ink,1)
 ax(X(-20),X(50),43.8,X(at),at,sz=6.39)
 headp(117.3,3,"b")
 sw(126.5,3.05,"Mean ridge","white",21,6.7,2.49,axis19)
 sw(150.66,3.05,"PRIES",focus19,23,6.7,2.62,focusDark19)
 u=subset(readD("F4_units"),panel=="GSE168710")
 b=subset(u,method=="Mean ridge"); f=subset(u,method=="PRIES")
 stopifnot(identical(b$unit,f$unit))
 xp=function(z)tr(log10(z),log10(c(.088,5.95)),c(128.2,165.5))
 yt=seq(14.64,38.7,length.out=4)
 rect(117.36,6,59.92,4.25,strip19)
 txt(117.88,8.11,'Donor',6.71)
 ct(146.25,8.11,'Omission MSE (log scale)',6.66)
 rect(117.4,yt[2]-3.66,59.93,7.32,fog19)
 txt(117.87,yt,b$unit,6.84)
 rt(176.8,yt,as.character(f$minimum),6.88,ink,1)
 rt(176.8,8.12,"Min. cells",6.72)
 vv=c(.1,.2,.5,1,2,5)
 gx(xp(vv),10.66,42.75,.58)
 for(i in 1:4){
  x0=xp(b$omit_mean[i]);x1=xp(f$omit_mean[i])
  ln(x0,yt[i]-1.06,x1,yt[i]+1.06,"#7B91AC",1.08)
  pt(x0,yt[i]-1.06,"white",21,2.47,axis19,.81)
  highmark(x1,yt[i]+1.06,2.9)
 }
 ax(xp(.088),xp(5.95),43.8,xp(vv),vv,sz=6.6)
 ln(1,50,177,50,rule,.75)
}
blood4=function(alt=FALSE){
 b=readD("F4_blood"); z=readD("F4_pbmc")
 headp(.45,59.2,"c")
 headp(104.8,59.2,"d")
 headp(130.3,59.2,"e")
 lig=c("IFNA","IFNB","IFNG","TNFA","TGFB1","IL1B","IL2","IL4","IL6","IL10","IL13","IL17A","IL22","GMCSF","EGF","IGF1","HGF")
 sym=label_lig(lig)
 row=z$cell
 stopifnot(setequal(row,b$cell),setequal(lig,b$signal))
 dx=4.31;dy=2.89;X=seq(31,by=dx,length.out=17);Y=seq(64,by=dy,length.out=22)
 x=X[match(b$signal,lig)];y=Y[match(b$cell,row)]
 short=gsub(" cell$","",row);short=gsub("gdT","γδ T",short)
 for(i in seq(1,22))ln(.79,Y[i]+dy*.5,127.74,Y[i]+dy*.5,rule,.37)
 rt(27.59,Y,short,7.12)
 pal=c("#F2F6FA","#CBDDF0","#88B2D6","#427EB4","#1F456F")
 col=ifelse(b$logratio<0,"#FBE2D1",rseq(pmax(0,b$logratio),1.05,pal))
 good=b$hit==1
 if(!alt){
  rect(x-dx/2,y-dy/2,dx+.02,dy+.02,col)
  for(i in 1:16)ln(X[i]+dx/2,Y[1]-dy/2,X[i]+dx/2,Y[22]+dy/2,"#FFFFFFBB",if(i%in%c(3,5,13))1.25 else .37)
  for(i in 1:21)ln(X[1]-dx/2,Y[i]+dy/2,X[17]+dx/2,Y[i]+dy/2,"#FFFFFFDD",.42)
  rect(X[1]-dx/2,Y[1]-dy/2,dx*17,dy*22,NA,'#95A9BD',.57)
  for(j in which(b$logratio<0))poly(x[j]+dx/2-c(.04,1.49,.04),y[j]-dy/2+c(.04,.04,1.49),red)
  pt(x[good],y[good],ifelse(b$logratio[good]>.53,'white',ink),21,1.43,ifelse(b$logratio[good]>.53,navy,'white'),.41)
 }else{
  pt(x,y,ifelse(b$logratio<0,coral,col),21,1+2.25*sqrt(abs(b$logratio)),alpha(subink,.4),.4)
  pt(x[good],y[good],ink,23,1.24,ink,.4)
 }
 # Global scale for all 374 entries; no row z-score or cell-specific rescaling.
 txt(7.25,59.3,expression(log[2]*" (mean ridge / PRIES)"),6.7,subink)
 rect(36.2,58,3.95,2.59,"#FBE2D1");poly(c(40.15,38.97,40.15),c(58,58,59.22),red);txt(40.85,59.32,"<0",6.45)
 gkey(52.4,59.3,14.65,pal,c("0","1.05"))
 pt(75.1,59.32,ink,21,1.36,ink,.35);txt(77.3,59.32,"Correct top hit",6.6)
 for(i in 1:17)txt(X[i]+.25,127.01,sym[i],6.90,ink,1,"right",55)
 # A different question on the right: paired changes in rank across cell types.
 xx=txmap(0,45,106.56,127.67)
 ct(116.86,134.13,"MSE gain (%)",6.88,ink)
 at=c(0,15,30,45)
 gx(xx(at),62.5,126.22,.56)
 rect(xx(0),Y-.84,xx(z$gain)-xx(0),1.68,blue)
 ln(xx(0),62.5,xx(0),126.3,"#8297A7",.61)
 ax(xx(0),xx(45),127.33,xx(at),at,NULL,6.55)
 rr=readD('F4_rank_change');rr=rr[match(lig,rr$signal),]
 stopifnot(identical(rr$signal,lig),all(rr$n==22))
 aa=readD('F4_ranks')
 yr=seq(64.42,124.82,length.out=17)
 xg=txmap(-18.1,25.4,142.83,176.65)
 ln(129.1,55.85,129.1,136,"#B8C7D6",.78)
 gx(xg(seq(-16,24,8)),62.58,126.22,.54)
 stopifnot(all(aa$rank_gain>=-16 & aa$rank_gain<=24))
 base19(xg(0),62.55,xg(0),126.41,.83)
 rt(141.67,yr,sym,6.91,ink)
 # Raw paired positions are retained in the source table. Avoid counting the same
 # first-place calls twice: here we use all ranks, separately for each stimulus.
 for(i in seq_len(17)){
   vals=aa$rank_gain[aa$signal==lig[i]]
   y=yr[i];x0=xg(rr$q25[i]);x1=xg(rr$q75[i])
   zcol=if(rr$mean_change[i]>=0)"#006F67" else "#A64530"
   un=if(rr$mean_change[i]>=0)"#8AC8B6" else "#F0AC92"
   ln(xg(min(vals)),y,xg(max(vals)),y,"#7D91A9",.82)
   rect(x0,y-.875,x1-x0,1.75,un)
   highmark(xg(rr$mean_change[i]),y,2.19,zcol)
 }
 pt(137.3,59.27,subink,23,2.08,ink,.43);txt(139.1,59.3,"Mean",6.46)
 rect(147.6,58.53,3.6,1.49,gray);txt(151.8,59.3,"IQR",6.46)
 ln(158.26,59.27,162.08,59.27,faint,.7);txt(162.89,59.3,'Range',6.48)
 at=seq(-16,24,8)
 ax(xg(-18.1),xg(25.4),127.33,xg(at),at,"Rank gain (positions)",6.42,7.03)
 ln(.65,137.65,177,137.65,rule,.78)
}
keratin4=function(){
 headp(.45,141.3,"f")
 sw(33.4,141.3,"Median",focus19,23,6.78,2.52,"white")
 sc=readD('F4_skin')
 sg=c("IFNA","IFNG","IL4","IL13","IL17A","TNFA")
 u=match(sc$signal,sg);sc$band=7-u;v=sc$logratio
 for(i in 1:6)sc$band[u==i]=7-i+swarm(v[u==i]*42,.91,1.49)/4.2
 meds=aggregate(logratio~signal,sc,median)
 meds$idx=7-match(meds$signal,sg)
 pp=ggplot(sc,aes(x=logratio,y=band))+
  geom_point(size=.999,stroke=.127,shape=21,color=alpha(navy,.47),fill=alpha(blue,.52))+
  geom_point(data=meds,aes(x=logratio,y=idx),size=1.87,shape=23,fill=focus19,colour="white",stroke=.28)+
  scale_y_continuous(limits=c(.47,6.53),breaks=6:1,labels=label_lig(sg),expand=c(0,0))+
  scale_x_continuous(limits=c(.068,1.03),breaks=c(.1,.4,.7,1.0),labels=sprintf("%.1f",c(.1,.4,.7,1.0)),expand=c(0,0))+
  labs(y=NULL,x=expression(log[2]*" MSE ratio (mean ridge / PRIES)"))+scop_theme(grid="x")+
  theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(margin=margin(r=1.2)))
 place_panel19(pp,8.98,144.29,47.45,22.71)
 headp(60.1,141.3,"g")
 ct(91.25,141.34,"Range over admissible pairings",6.82,ink)
 pr=readD("F4_pairing")
 xp=txmap(-32,23,79,117.7); yy=c(147.8,155.4,163)
 at=c(-30,-20,-10,0,10,20)
 rect(79.15,144.34,xp(0)-79.15,22.18,fog19)
 gx(xp(at),144.34,166.52,.62)
 base19(xp(0),144.27,xp(0),166.54)
 txt(60.5,yy,c("IL-17A","TNF","Mean loss"),6.72,ink,c(1,1,2))
 for(i in seq_along(yy)){
  l=xp(pr$min_reduction_pct[i]);r=xp(pr$max_reduction_pct[i])
  stopifnot(l<xp(0),r>xp(0))
  ln(l,yy[i],xp(0),yy[i],coral,1.77,1,'butt')
  ln(xp(0),yy[i],r,yy[i],sea,1.77,1,'butt')
  pt(l,yy[i],coral,21,2.2,red,.66);pt(r,yy[i],sea,21,2.2,sea,.66)
 }
 ax(xp(-32),xp(23),167.0,xp(at),at,"MSE reduction (%)",sz=6.42)
 headp(122.4,141.3,"h")
 ref=readD('F4_refswap')
 sw(135.13,141.56,"Mean ridge","white",21,6.6,2.42,axis19)
 sw(158.7,141.56,"PRIES",focus19,23,6.59,2.62,focusDark19)
 yy=c(150.74,160.93);labs=c("Local","Archive")
 txt(122.18,yy,labs,6.78)
 for(j in 1:2){
   values=sapply(c('Mean ridge','PRIES'),function(m) sapply(labs,function(k){
    d=ref[ref$source==k & ref$method==m,]
    if(j==1)1000*mean(d$omission) else 100*mean(d$recall)
   }))
   xp=if(j==1)txmap(23,47,134.72,153.83) else txmap(45,105,157.89,176.72)
   ii=if(j==1)c(25,35,45) else c(50,75,100)
   gx(xp(ii),147.68,165.93,.64)
   stopifnot(min(values)>min(ii),max(values)<max(ii))
   ln(xp(values[,1]),yy,xp(values[,2]),yy,"#97ACBA",1.49)
   pt(xp(values[,1]),yy,"white",21,2.31,axis19,.8)
   highmark(xp(values[,2]),yy,2.91)
   ax(xp(min(ii)),xp(max(ii)),167.0,xp(ii),ii,NULL,6.45)
   if(j==1) ct(xp(ii[2]),174.23,expression("Omission MSE"~(10^{-3})),6.07) else ct(xp(ii[2]),174.23,"Recall@2 (%)",6.48)
 }

}
f4=function(alt=FALSE){
 systems4()
 pushViewport(viewport(x=mm(0),y=top(-4.5),width=mm(178),height=mm(178),just=c('left','top')))
 blood4(alt)
 keratin4()
 popViewport()
}
