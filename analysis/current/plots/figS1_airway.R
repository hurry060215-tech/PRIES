# Original V16 training example, now beside the ASMC sample design.
airway_training=function(){
  pushViewport(viewport(x=unit(0,'mm'),y=unit(1,'npc')+unit(58,'mm'),just=c('left','top'),width=mm(178),height=mm(115)))
 headp(.7,62,'a')
 hm_key(50.1,62,18,1.5)
 headp(106,62,'b')
 dd=readD("F1_train")
 yy=74+(0:11)*2.93
 only=dd[match(1:12,dd$order),]
 rt(15.9,yy,only$label,6.99,ink,3)
 for(i in 1:2){
  d=dd[dd$arm==c("IL13","IL17A")[i],]; or=17.1+43.3*(i-1)
  strip_heat19(or,65.16,41.5,3.6,c("IL-13","IL-17A")[i],6.98,light(c(blue,orange)[i],.17))
  names1=c("Scaled","Mean","Deviation")
  ct(or+c(9,20.7,32.6),70.8,names1,6.65,subink)
  for(k in 1:3){
   a=if(k==2)d[d$pair==1,] else d
   cw=if(k==2)3.15 else .405
   xx=or+c(0,19.2,23.4)[k]+(a$pair-1)*cw
   rect(xx,yy[a$order]-1.37,cw+.001,2.73,eff_colour(a[[c('T','Q','R')[k]]],1.5))
  }
  ln(or+19.2,72.2,or+22.3,72.2,c(a13,a17)[i],1.2)
  ln(or,yy[6]+1.46,or+41.5,yy[6]+1.46,"white",1.02)
 }
 ct(59,111,expression("Matched donor order   ·   scaled "*log[2]*" response"),6.5,subink)
 d=readD('F1_training_PCA');x=txmap(-10.44,10.44,117.5,175.4);y=txmap(-8.8,8.8,105.3,70.5)
 gx(x(seq(-10,10,5)),71.2,104.67);gy(y(seq(-8,8,4)),117.9,175.12)
 sw(126,67,"IL-13",a13);sw(146,67,"IL-17A",a17,24);sw(163.3,67,'Mean','white',23,6.6,2.6,ink)
 for(k in 1:2){
   q=d[d$arm==c('IL13','IL17A')[k],];p=chull(q$pc1,q$pc2)
   co=c(blue,orange)[k];dk=c(navy,tawny)[k]
   poly(x(q$pc1[p]),y(q$pc2[p]),light(co,.115),light(co,.46),.61)
   pt(x(q$pc1),y(q$pc2),alpha(co,.78),c(21,24)[k],1.65,dk,.43)
   pt(x(mean(q$pc1)),y(mean(q$pc2)),"white",23,3.2,ink,.83)
 }
 ax(117.5,175.4,105.3,x(seq(-10,10,5)),seq(-10,10,5),sprintf("PC1 (%.1f%%)",100*d$frac1[1]))
 ay(117,70.5,105.3,y(seq(-8,8,4)),seq(-8,8,4),sprintf("PC2 (%.1f%%)",100*d$frac2[1]),8.5)
 popViewport()
}
