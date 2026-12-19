# Query-paired diagnostics, row-normalized errors and study-grouped comparisons.
f2=function(){
 d=readD('F2_studies');b=readD('F2_summary')
 n=nrow(d)
 # panel a: one paired point per query, exact marginal densities on log10 axes.
 headp(.45,3,'a')
 xl=c(-3.13,.79)
 x=txmap(xl[1],xl[2],13.5,50.5);y=txmap(xl[1],xl[2],46.7,9.7)
 xx=log10(d$oracle_frozen);yy=log10(d$pries)
 stopifnot(max(xx,yy)<xl[2],min(xx,yy)>xl[1])
 u=stripden(xx,min(xl),max(xl));v=stripden(yy,min(xl),max(xl))
 poly(x(u$x),8.3-3.45*u$y,light(gray,.46),subink,.54)
 poly(51+v$y*2.73,y(v$x),light(blue,.40),navy,.52)
 # Shading separates the two sides of the identity line.
 poly(x(c(-3,-3,.7)),y(c(-3,.7,.7)),fog19)
 k=c(-3,-2,-1,0,log10(5));vals=c("0.001","0.01","0.1","1","5")
 gx(x(k),9.98,46.1);gy(y(k),13.99,50.32)
 base19(x(-3),y(-3),x(.7),y(.7),.87,axis19)
 m=yy<xx
 pt(x(xx[m]),y(yy[m]),alpha(blue,.54),21,1.26,alpha('white',.33),.25)
 pt(x(xx[!m]),y(yy[!m]),coral,23,2.57,red,.49)
 txt(15.34,13.48,paste0(sum(m),' / ',n),9.1,ink,2)
 txt(15.34,17.33,"below floor",6.95,ink)
 sw(33.2,42.6,paste0(sum(!m),' above'),coral,23,6.64,2.42,red)
 ax(13.5,50.5,46.7,x(k),vals,'Mean-space MSE floor',6.68)
 ay(13.5,9.7,46.7,y(k),vals,'PRIES MSE',11.18,6.62)
 # b: distances to three best-in-span projections, no hidden truncation.
 headp(56.6,3,'b')
 xb=txmap(-4.24,4.24,58.55,111.65)
 cmp=list(d$oracle_frozen,d$oracle_union,d$oracle_all_profiles)
 ticks=-4:4
 for(i in seq_len(3)){
   g=log2(cmp[[i]]/d$pries)
   stopifnot(min(g)>-4.24,max(g)<4.24)
   co=c(blue,mint,purple)[i];dk=c(navy,sea,purple)[i]
   by=c(18.3,31.2,44.1)[i]
   gx(xb(seq(-4,4,2)),by-7.92,by+1.2,.53)
   ln(xb(-4),by,xb(4),by,"#C6D2DD",.52)
   k=stripden(g,-4.24,4.24)
   poly(xb(k$x),by-7.36*k$y,light(co,.48),dk,.94)
   base19(xb(0),by-8.07,xb(0),by+1.53,.66,subink)
   ln(xb(quantile(g,.25)),by+.91,xb(quantile(g,.75)),by+.91,dk,1.67)
   pt(xb(median(g)),by+.91,"white",21,1.43,dk,.55)
   txt(58.6,by-10.36,c('Unscaled means','Scaled + unscaled means','All profiles')[i],6.84,ink)
   rt(111.9,by-10.36,paste0(sum(g>0),' / ',length(g)),6.78,ink)
 }
 ax(58.55,111.65,46.7,xb(ticks),ticks,expression(log[2]*' (floor / PRIES MSE)'))
 # c: paired effects in original MSE units, including uncertainty.
 headp(115.3,3,'c')
 k=readD('F2_intervals'); k=k[k$metric=='mse',]
 k=k[match(c("PRIES","No calibration","Scaled + PRESS","Scaled ridge","Profile ridge"),k$control),]
 xc=txmap(-.43,3.33,143.4,164.35);yc=13.9+(0:4)*7.05
 rect(117.1,10.6,60,6.42,soft19)
 gx(xc(0:3),10.6,45.8)
 base19(xc(0),10.6,xc(0),45.8)
 ct(129.3,6,'Comparator − PRIES',6.6,subink)
 ct(154.1,6,"95% interval",6.5,subink)
 rt(176.7,6,"MSE",6.55,subink,2)
 rt(142,yc,c("PRIES","Uncalibrated PRIES","Scaled + PRESS","Scaled profile ridge","Profile ridge"),6.78,ink,c(2,rep(1,4)))
 co=c(focus19,orange,sea,purple,blue)
 ptr=2:5
 ln(xc(-k$lo95[ptr]*1000),yc[ptr],xc(-k$hi95[ptr]*1000),yc[ptr],subink,1.0)
 for(w in c('lo95','hi95'))ln(xc(-k[[w]][ptr]*1000),yc[ptr]-.71,xc(-k[[w]][ptr]*1000),yc[ptr]+.71,subink,.69)
 pt(xc(-k$delta*1000),yc,co,c(23,24,21,22,21),c(2.8,1.98,1.36,1.85,2.09),c("white",rep(ink,4)),.48)
 rt(176.9,yc,sprintf("%.5f",k$baseline),6.76,ink,c(2,rep(1,4)))
 ax(143.4,164.8,46.7,xc(0:3),0:3,expression("\u0394MSE"~(10^{-3})))
 ln(.5,57,177.5,57,rule)
 headp(.45,61.3,"d")
 headp(87.5,61.3,"e")
 headp(138,61.3,'f')
 l=readD('F2_ligands')
 # Equal ranking of rows and columns. Fixed family blocks, no post-hoc ordering by score.
 ord=c('IFNA','IFNB','IFNG','TNFA','TGFB1','IL1B','IL2','IL4','IL6','IL10','IL13','IL17A','IL22','GMCSF','EGF','FGF2','HGF','IGF1','VEGFA','CXCL12','BMP2','BMP4','WNT3A')
 stopifnot(setequal(ord,l$ligand))
 l=l[match(ord,l$ligand),]
 n1=length(ord);row=function(i)66.62+(i-1)*2.67
 col=function(i)22.65+(i-1)*2.74
 y0=row(1)-1.33;y1=row(n1)+1.33
 sw(27.9,61.6,"Correct",blue,21,6.61,2.35,navy)
 sw(43.52,61.6,"Other",coral,21,6.61,2.35,red)
 for(i in 1:3){
   pt(55+8.9*(i-1),61.6,gray,21,3.07*sqrt(c(.1,.5,1)[i]),subink,.4)
   txt(56.85+8.9*(i-1),61.6,c('10','50','100')[i],6.3)
 }
 txt(80,61.6,"%",6.64,subink)
 rt(19.2,61.38,expression(italic(n)),6.97,ink)

 for(j in c(4,14))rect(1,row(j)-1.329,176.2,if(j==4)2*2.67 else 7*2.67,tint)
 for(xi in c(0,25,50,75,100))gx(89.5+(126-89.5)*xi/100,y0,y1,.47)
 for(y in seq(1,n1))if(!y%in%c(3,5,13,20,23))ln(1,row(y)+1.334,177,row(y)+1.334,"#E7ECF0",.36)
 for(i in c(3,5,13,20)){
    ln(1,row(i)+1.34,177,row(i)+1.34,"#BCCAD8",.66)
    ln(col(i)+1.37,y0,col(i)+1.37,y1,"#BCCAD8",.56)
 }
 txt(1.3,row(1:n1),label_lig(ord),7.06,ink)
 rt(19.29,row(1:n1),l$n,6.57,subink)

 ln(20.7,y0,20.7,y1,gray,.52)
 z=readD("F2_confusion");z=z[z$count>0,]
 hit=z$target==z$called
 pt(col(match(z$called,ord)),row(match(z$target,ord)),ifelse(hit,blue,coral),21,3.18*sqrt(z$share),ifelse(hit,navy,red),.37)
 txt(col(1:n1)+.1,y1+1.25,label_lig(ord),6.89,ink,1,"right",56)
 ct(51.7,y1+11.38,"First-ranked signal",6.8,ink)
 # Readout on the same 23 rows.
 sw(91.6,61.6,'Scaled + PRESS',"white",21,6.68,2.25,sea)
 sw(120.24,61.6,'PRIES (%)',focus19,23,6.68,2.63,focusDark19)

 xe=txmap(0,1,89.5,126);ye=row(1:n1)

 delta=l$recall-l$base_recall;tie=abs(delta)<1e-13
 vary=which(!tie)
 if(length(vary))rect(pmin(xe(l$base_recall[vary]),xe(l$recall[vary])),ye[vary]-.41,
   abs(xe(l$recall[vary])-xe(l$base_recall[vary])),.82,
   '#BCCAD6')
 pt(xe(l$base_recall),ye,'white',21,2.41,sea,.83)
 pt(xe(l$recall),ye,focus19,23,ifelse(tie,1.37,2.23),focusDark19,.42)
 rt(134.05,ye,sprintf('%.0f',l$recall*100),6.76,ink,1)
 ax(89.5,126,y1+.5,xe(seq(0,1,.25)),seq(0,100,25),"Top-1 (%)",6.9,10.9)
 xf=txmap(-.42,.82,139.2,176);g=1000*(l$base-l$mse)
 gx(xf(c(-.4,.4,.8)),y0,y1,.45)
 base19(xf(0),y0,xf(0),y1,.82)
 # Exact signed, zero-based bars. Near-zero differences remain near zero.
 colm=ifelse(g>=0,"#2C9D83","#D67555")
 rect(pmin(xf(0),xf(g)),ye-.77,abs(xf(g)-xf(0)),1.54,colm)
 txt(144.7,61.6,'Scaled + PRESS − PRIES',6.79,subink)
 ax(139.2,176,y1+.5,xf(c(-.4,0,.4,.8)),c('−0.4','0','0.4','0.8'),expression("\u0394MSE"~(10^{-3})),6.9,10.9)

 ln(1,141,177,141,rule,.78)
 # Paired Top-1 and Top-3 positions and differences, sharing all nine rows.
 headp(.55,145.3,'g')
 z=readD("F2g_recovery")
 stopifnot(all(z$n==736),nrow(z)==9,identical(z$method[1],"PRIES"),all(z$top1<=z$top3))
 xx=txmap(43,92,42.4,103.0);xp=txmap(-5.91,30.92,110.6,175.35)
 yy=seq(149.93,175.2,length.out=9)
 rect(7.5,yy[4]-1.56,169.36,yy[8]-yy[4]+3.12,'#F3F6F9')
 rect(7.5,yy[1]-1.54,169.36,3.08,soft19)
 rect(7.52,yy[4]-1.56,4.51,yy[8]-yy[4]+3.12,"#E5EBF1")
 ct(9.55,yy[6],"Lignature",6.62,ink,1,90)
 rt(40.55,yy,z$method,6.98,ink,c(2,rep(1,8)))
 ticks=seq(45,90,by=5)
 gx(xx(ticks),148.31,176.72,.51)
 gx(xp(seq(-5,30,5)),148.31,176.72,.51)
 ln(106.98,147.96,106.98,177,rule,.73)
 base19(xp(0),148.25,xp(0),176.7,.79,subink)
 sw(52,145.23,'Top 1',blue,21,6.96,2.26,navy)
 sw(75.3,145.23,'Top 3','white',23,6.96,2.51,sea)
 ct(142.1,145.23,'Paired difference (95% interval)',6.81)
 stopifnot(all(z$top1*100>45),all(z$top3*100<90))
 ln(xx(z$top1*100),yy,xx(z$top3*100),yy,"#96AABB",1.26)
 pt(xx(z$top1*100),yy,blue,21,2.24,navy,.54)
 pt(xx(z$top3*100),yy,"white",23,2.57,sea,.93)
 ix=2:nrow(z)
 for(j in 1:2){
  yv=yy[ix]+c(-.618,.618)[j]
  lo=z[ix,c('lo95_pp','lo953_pp')[j]];hi=z[ix,c('hi95_pp','hi953_pp')[j]]
  est=z[ix,c('delta_pp','delta3_pp')[j]];co=c(blue,sea)[j]
  stopifnot(all(lo>=-5),all(hi<=30))
  ln(xp(lo),yv,xp(hi),yv,co,1.08)
  pt(xp(est),yv,c(blue,"white")[j],c(21,23)[j],c(1.73,1.99)[j],c(navy,sea)[j],.6)
 }
 ct(xp(12.65),yy[1],"Reference",6.66)
 ax(xx(45),xx(90),177.24,xx(ticks),ticks,"Stimulus recovery (%)",6.66,7.43)
 ax(xp(-5),xp(30),177.24,xp(seq(-5,30,5)),seq(-5,30,5),"PRIES − comparator (percentage points)",6.61,7.43)
}
