# Expected magnitude and ranking under fixed-block label permutations.
# The largest marks are reference values; all shuffled values remain visible.
supp2=function(){
 q=readD("F2_shuffles")
 stopifnot(q$mapping[1]=="actual",nrow(q)==101)
 for(i in 0:1){
  z=i*89.3
  headp(z+.6,3.5,c('a','b')[i+1])
  xx=if(i==0)txmap(100.65,101.95,z+5,z+84) else txmap(-1.8,71.8,z+5,z+84)
  a=if(i==0)q$mse*1000 else q$top1*100
  at=if(i==0)c(100.7,101,101.3,101.6,101.9) else seq(0,70,10)
  gx(xx(at),9.91,26.36,.55)
  v=a[-1]
  lo=xx(min(v)); hi=xx(max(v)); d=stripden(xx(v),lo-2,hi+2)
  by=18
  poly(c(d$x[1],d$x,tail(d$x,1)),c(by,by-d$y*9,by),light(lilac,.40),purple,.67)
  pt(xx(v),22.2+swarm(xx(v),1.5,3.6),alpha(lilac,.74),21,1.6,purple,.44)
  pq=quantile(v,c(.25,.50,.75))
  ln(xx(pq[1]),17.9,xx(pq[3]),17.9,purple,1.63)
  pt(xx(pq[2]),17.9,"white",21,2.18,purple,.73)
  ln(xx(a[1]),10,xx(a[1]),26.8,focus19,.77,2)
  pt(xx(a[1]),17.9,focus19,23,3.36,"white",.64)
  ct(z+c(21,66)[i+1],8,c("Original labels","Original labels")[i+1],6.65,navy,2)
  ct(z+c(70,25)[i+1],7.15,"100 permutations",6.56,purple)
  txt(xx(a[1])+c(2.5,-2.5)[i+1],17.9,c(sprintf("%.3f",a[1]),sprintf("%.2f%%",a[1]))[i+1],6.84,navy,2,c("left","right")[i+1])
  ax(z+5,z+84,27,xx(at),if(i==0)sprintf("%.1f",at) else at,if(i==0)expression(MSE~(10^{-3})) else "Top-1 (%)")
 }
 ln(1,38.3,177,38.3,rule)
 headp(.6,42,"c")
 sw(32.8,42,"Mean ridge",gray,21,6.31,2.13,subink);sw(51.1,42,"PRIES",focus19,23,6.53,2.63,"white")
 d=readD('F3_axes')
 d=subset(d,panel%in%c("ASMC22","ASMC45_CV"))
 X=txmap(4.1,25.9,31,62.5);Y=c(49,54.3,61,66.3)
 for(i in 1:2){
   h=if(i==1)1 else 3
   vbr(16,Y[h]-1.5,Y[h+1]+1.5,c(navy,sea)[i])
   rt(14.6,mean(Y[h:(h+1)]),c("Holdout","CV")[i],6.68,c(navy,sea)[i],2)
 }
 txt(17.5,Y,c("Shared","Direction","Shared","Direction"),6.4)
 gx(X(seq(5,25,5)),46.32,69.22)
 ln(X(d$reference*1000),Y-.83,X(d$pries*1000),Y+.83,gray,1.0)
 pt(X(d$reference*1000),Y-.83,gray,21,2.4,subink)
 highmark(X(d$pries*1000),Y+.83,2.87)
 at=seq(5,25,5);ax(X(5),X(25),70,X(at),at,expression(MSE~(10^{-3})))
 headp(65,42,"d")
 t=readD("F2_timing")
 xx=txmap(-14,368,78.4,113.1);yy=50.4+(0:3)*5.04
 txt(78,46.2,'Spectral',6.5,sea);txt(104,46.2,'Direct',6.47,subink)
 rt(77,yy,c("Run 1","Run 2","Run 3","Replay"),6.54)
 gx(xx(c(0,100,200,300,350)),48.47,69.6)
 ln(xx(t$fast_s),yy,xx(t$direct_s),yy,gray,1.04)
 pt(xx(t$fast_s),yy,mint,21,2.23,sea);pt(xx(t$direct_s),yy,gray,22,2.13,ink)
 rt(124.35,yy,sprintf('%.2f×',t$speedup),6.5,navy,2)
 ax(78.4,113.1,70,xx(c(0,100,200,300,350)),c(0,100,200,300,350),'Elapsed time (s)',6.48,7.15)
 headp(127.3,42,"e")
 pp=readD("F1_calibration")
 x=txmap(-.05,1.67,129,176.1)
 gx(x(seq(0,1.6,.4)),45.67,69.6,.59)
 ln(x(1),45.7,x(1),69.6,gray,.72,2)
 for(i in 1:2){
  vals=pp$c[pp$panel==c('LOSO','ASMC')[i]]
  y=c(54.5,66.6)[i];co=c(mint,blue)[i];dk=c(sea,navy)[i]
  k=stripden(vals,0,1.65)
  poly(c(x(0),x(k$x),x(1.65)),c(y,y-k$y*7.65,y),light(co,.38),dk,.75)
  ln(x(quantile(vals,.25)),y+.88,x(quantile(vals,.75)),y+.88,dk,1.75)
  pt(x(median(vals)),y+.88,'white',21,1.7,dk)
  txt(129,y-6.71,c("Archive","ASMCs")[i],6.6,ink,2)
  txt(129,y-3.44,paste0("n = ",length(vals)),6.35,subink)
 }
 ax(x(0),x(1.65),70,x(seq(0,1.6,.4)),seq(0,1.6,.4),expression("PRESS factor "*italic(c)))
}
