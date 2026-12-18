# Each stimulus nominates its largest absolute training mean. Shared genes appear once.
# The same 16 fitting genes are shown on both maps. Neither plot uses any evaluation outcome.
overview_matrices=function(pair_style="bubble"){
 d=readD("F1_reference")
 stopifnot(nrow(d)==368,sum(d$anchor)==23,length(unique(d$gene))==16)
 lev=label_lig(d$stimulus[match(1:23,d$col)])
 xs=seq(17.3,86.18,length.out=23);ys=seq(8.75,49.33,length.out=16)
 dx=diff(xs)[1];dy=diff(ys)[1]
 pal=effect_palette
 qpal=c("#EBF5F4","#A4D9C5","#57B592","#128578","#145773")
 height=2.42
 for(i in 1:2){
   x0=if(i==1)0 else 89.35
   y=ys[d$row];x=x0+xs[d$col]
   if(i==1){
     headp(.55,4,'b')
     txt(25.2,3.87,expression('Mean '*log[2]*' response'),6.95)
     gkey(57.6,3.87,20,pal,c('-2','0','2'),2.25,6.4)
   }else{
     headp(x0+.55,4,'c')
     txt(x0+18.6,3.87,'RMS deviation',6.98)
     if(pair_style=='bubble'){
       for(j in 1:3){
         k=c(.25,1,2.5)[j];r=c(45,59,72)[j]+x0
         pt(r,3.87,rseq(k,2.5,qpal),21,3.03*sqrt(k/2.5),sea,.38)
         txt(r+1.85,3.87,c("0.25","1","2.5")[j],6.65,subink)
       }
     }else gkey(x0+59.55,4,19,qpal,c('0','2.5'),2.28,6.4)
   }
   rt(x0+14.8,ys,d$gene[match(1:16,d$row)],7.08,ink,3)
   if(i==1) {
     rect(x-dx/2,y-dy/2,dx+.02,dy+.02,ramp(d$mean_response,2,pal))
     gx(xs[-23]+dx/2,ys[1]-dy/2,ys[16]+dy/2,.36,"#FFFFFFDC")
     gy(ys[-16]+dy/2,xs[1]-dx/2,xs[23]+dx/2,.35,"#FFFFFFDC")
     ak=which(d$anchor==1)
     rect(x[ak]-dx/2+.08,y[ak]-dy/2+.08,dx-.16,dy-.16,NA,"#23384E",.58)
     rect(xs[1]-dx/2,ys[1]-dy/2,23*dx,16*dy,NA,"#93A9BD",.49)
   }else if(pair_style=='bubble'){
     gy(ys,x0+xs[1]-dx/2,x0+xs[23]+dx/2,.47)
     gx(x0+xs,ys[1]-dy/2,ys[16]+dy/2,.48)
     fill=rseq(d$rms_deviation,2.5,qpal)
     pt(x,y,fill,21,3.03*sqrt(d$rms_deviation/2.5),alpha("#276866",.76),.35)
   }else{
     rect(x-dx/2+.024,y-dy/2+.024,dx-.048,dy-.048,rseq(d$rms_deviation,2.5,qpal))
   }
   for(k in c(3,5,13,20)){
    ln(x0+xs[k]+dx/2,7.42,x0+xs[k]+dx/2,50.71,if(i==1)"white" else "#C7D5E2",1.08)
   }
   txt(xs+x0+.65,51.73,lev,6.86,ink,1,'right',53)
 }
}
