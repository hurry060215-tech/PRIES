# Contrasts defined by experimental arm; no fitting on displayed holdouts.
f3=function(){
 t=readD("F3_donors");n=nrow(t)
 headp(.45,3,"a")
 culture(12.7,15.2,0,13.4);culture(39.5,15.2,1,13.4)
 culture(12.7,34.2,2,13.4);culture(39.5,34.2,3,13.4)
 ct(12.7,21.5,"Vehicle",7);ct(39.5,21.5,"IL-13",6.65,navy,2)
 ct(12.7,40.5,"IL-17A",6.65,tawny,2);ct(39.5,40.5,"Both",6.6,ink,2)
 ln(19.9,16,32.4,16,gray,.68,3);ln(12.7,24,12.7,28,gray,.68,3)
 arr(32,34.7,20.2,34.7,navy,1.1,1.28)
 ct(26.1,31.5,"−IL-13",6.5,navy,2)
 arr(39.5,28,39.5,23.8,tawny,1.1,1.25)
 txt(40.55,26.3,"−IL-17A",6.45,tawny,2)
 # Measured concordance uses the original grouping, independent of estimated weights.
 # Distributions on one scale; third row is the difference within each donor.
 headp(51.6,3,"b")
 x=txmap(-.556,1.056,66.95,98.62)
 gx(x(c(-.5,.5,1)),7.92,33.54)
 base19(x(0),7.92,x(0),33.54)
 for(k in 1:3){
   g=list(t$single13,t$single17,t$single13-t$single17)[[k]]
   stopifnot(min(g)>-.45,max(g)<1.)
   y=c(13.05,21.9,30.60)[k]; co=c(blue,orange,mint)[k];dk=c(navy,tawny,sea)[k]
   dr=stripden(g,-.52,1.03,bw="nrd0")
   poly(c(x(-.52),x(dr$x),x(1.03)),c(y-1.27,y-1.27-4.09*dr$y,y-1.27),light(co,.40),dk,.52)
   gt=swarm(x(g),1.18,1.36)
   pt(x(g),y+gt,alpha(co,.81),c(21,24,21)[k],1.58,dk,.48)
   pt(x(mean(g)),y-2.4,"white",23,2.15,dk,.68)
   rt(65.3,y-.8,c("IL-13","IL-17A","Paired Δ")[k],6.9,ink,1)
   rt(107.02,y-.8,sprintf("%.3f",mean(g)),6.58,ink,1)
 }
 at=c(-.5,0,.5,1)
 ax(66.95,98.62,34.48,x(at),c('-0.5','0','0.5','1'),"Cosine similarity",6.47,6.56)
 # For each donor show the actual signed weights of both treatments,
 # with the strongest competitor from the same fitted 30-candidate panel.
 headp(109,3,"c")
 sw(116.42,8.4,"IL-13",a13,21,6.52,2.37,navy)
 sw(131,8.4,"IL-17A",a17,24,6.52,2.26,tawny)
 ln(148.4,8.4,151.45,8.4,subink,.84,2);txt(152.56,8.4,"Top alternative",6.39,subink)
 xx=seq(121.5,175.4,length.out=n)
 ca=readD('F3_candidates')
 high=do.call(rbind,lapply(t$unit,function(u){
   v=ca[ca$donor==u & ca$ref_type=='prior',]
   v[which.max(v$weight),]}))
 yc=txmap(-.31,1.055,34.48,11.28)
 missed=which(t$recall<1)
 stopifnot(identical(missed,which(pmin(t$score13,t$score17)<high$weight)),all(high$signal[missed]==t$rank2[missed]))
 rect(xx[missed]-1.18,11.32,2.36,22.49,"#FCE9DF")
 gy(yc(c(.25,.5,.75,1)),120.7,176.5)
 gx(xx[c(1,5,10,15,20,22)],11.6,33.85,.46)
 base19(120.95,yc(0),176.5,yc(0),.84,axis19)
 ay(119.9,11.58,34.46,yc(c(-.25,0,.25,.5,.75,1)),c('−0.25','0','0.25','0.50','0.75','1'),"Weight margin",dx=9.57,sz=6.21)
 mar13=t$score13-high$weight;mar17=t$score17-high$weight
 stopifnot(min(c(mar13,mar17))>-.185,max(c(mar13,mar17))<1.055)
 stopifnot(all(abs((as.numeric(mar13>0)+as.numeric(mar17>0))/2-t$recall)<1e-10))
 pt(xx,yc(mar13),a13,21,2.02,navy,.52)
 pt(xx,yc(mar17),a17,24,2.05,tawny,.54)
 # Annotate the two negative-margin donors with their top competing prior.
 txt(xx[missed[1]]+1.6,yc(mar17[missed[1]])+1.1,label_lig(high$signal[missed[1]]),5.85,tawny,2)
 txt(xx[missed[2]]+1.6,yc(mar17[missed[2]])+2.2,label_lig(high$signal[missed[2]]),5.85,tawny,2)
 # The two highlighted donors have a non-applied stimulus in the top two.
 tick=c(1,5,10,15,20,22)
 ax(119.9,176.95,34.48,xx[tick],tick,'Donor',6.39,6.43)
 ln(1,43.43,177,43.43,rule,.67)
 d=readD('F3_genes')
 stopifnot(nrow(d)==528,!anyDuplicated(d[,c("target","donor","order")]))
 # Common log2 mapping, training-defined gene order, donor columns fixed one to one.
 for(i in 1:2){
   x0=c(.3,89.56)[i]
   g=d[d$target==c("IL13","IL17A")[i],]
   headp(x0,46.98,c("d","e")[i])
   top0=49.60;dh=3.276;yy=top0+(0:11)*dh
   rt(x0+14.64,yy+dh*.5,g$symbol[match(1:12,g$order)],7.14,ink,3)
   ct(x0+9.66,46.98,c("−IL-13","−IL-17A")[i],6.84,ink)
   ln(x0+5.24,48.8,x0+14.53,48.8,c(blue,orange)[i],1.32,1,"butt")
   for(j in 1:2){
     org=x0+c(15.82,52.13)[j];step=1.539
     strip_heat19(org,45.19,step*22,3.65,c("Measured","Predicted")[j],7.06,strip19)
     x=org+(as.numeric(sub("^D","",g$donor))-1)*step
     y=top0+(g$order-1)*dh
     stopifnot(identical(sort(unique(g$donor)),sprintf("D%02d",1:22)))
     rect(x,y,step+.031,dh+.03,eff_colour(g[[c("measured","predicted")[j]]],1.5))
     # Delicate grid, identical on both arms. No invented clustering or row scaling.
     for(l in 1:11)ln(org,top0+l*dh,org+step*22,top0+l*dh,"#FFFFFFDC",.34,1,"butt")
     for(l in 1:21)ln(org+l*step,top0,org+l*step,top0+dh*12,"#FFFFFF72",.189,1,"butt")
     rect(org,top0,step*22,12*dh,NA,"#94A5B5",.42)
     at=c(1,6,11,16,22)
     ct(org+step*(at-.5),91.16,at,6.61,ink)
   }
 }
 ct(42.06,95.11,"Donor",6.89);ct(140.8,95.11,"Donor",6.89)
 txt(56.16,95.08,expression(log[2]*' change'),6.85)
 hm_key(80.9,95.08,23,1.5)
 ln(1,98.4,177,98.4,rule,.71)
 headp(.5,101,"f")
 headp(55,101,"g")
 headp(126.2,101,"h")
 # One point per donor. Both gains use the corresponding mean ridge error in that donor.
 cx_gain=100*(1-t$combined/t$combined_base);cy_gain=100*(1-t$omission/t$omission_base)
 stopifnot(all(cx_gain>=10 & cx_gain<=45),all(cy_gain> -5 & cy_gain<=30),sum(cy_gain>0)==19)
 xp=txmap(8.1,51.9,13.28,51.2);yp=txmap(-6.8,31.8,140.5,103)
 rect(xp(9.4),yp(0),xp(50.7)-xp(9.4),yp(-5.8)-yp(0),fog19)
 xt=c(10,20,30,40,50);yt=c(-5,0,10,20,30)
 gx(xp(xt),yp(30.46),yp(-5.45))
 gy(yp(yt),xp(9.55),xp(50.44))
 base19(xp(9.45),yp(0),xp(50.7),yp(0),.82,subink)
 low=cy_gain<0
 stopifnot(all(cy_gain!=0),sum(low)==3L)
 txt(5.1,101.05,"Omission MSE",6.44,ink)
 sw(23.23,101.05,sprintf("Lower (%d)",sum(!low)),alpha(sea,.78),21,6.45,2.32,"#105F61")
 sw(39.4,101.05,sprintf("Higher (%d)",sum(low)),coral,23,6.45,2.32,red)
 pt(xp(cx_gain),yp(cy_gain),ifelse(low,coral,alpha(sea,.78)),ifelse(low,23,21),2.32,ifelse(low,red,"#105F61"),.57)
 ax(13.28,51.2,140.5,xp(xt),xt,'Combined MSE gain (%)',6.51)
 ay(13.28,103,140.5,yp(yt),yt,'Omission MSE gain (%)',10.16,6.72)
 # Predictions from the previously inspected holdout and donor cross-validation stay separate.
 z=readD("F3_endpoints")
 ctrl=c("Zero","Fixed reference","Mean ridge","Channel closure","Scaled midpoint","PRIES")
 gg=matrix(0,length(ctrl),2)
 for(kk in 1:2){
  for(jj in seq_along(ctrl)){
    vec=z$omit_mean[z$method==ctrl[jj] & z$panel==c("ASMC22","ASMC45_CV")[kk]]
    stopifnot(length(vec)==c(22,45)[kk])
    gg[jj,kk]=1000*mean(vec)
  }
 }
 xg=txmap(18.9,51,79.6,112.34); yg=108.1+seq(0,by=5.27,length.out=6)
 stopifnot(min(gg)>20,max(gg)<50)
 rect(55.84,yg[6]-2.42,67.47,4.84,soft19)
 sw(102.0,101,"Holdout",blue,21,6.79,2.32,navy)
 sw(74.8,101,"Fivefold CV","white",23,6.79,2.5,purple)
 rt(122.87,101,"MSE",6.55,subink,2)
 rt(78.23,yg,ctrl,6.88,ink,c(1,1,1,1,1,2))
 gx(xg(seq(20,50,5)),104.97,139)
 gy(yg,79.72,112.06,.44,"#DDE6EF")
 for(j in 1:6){
   ln(xg(gg[j,1]),yg[j],xg(gg[j,2]),yg[j],"#95A5B9",1.24)
 }
 pt(xg(gg[,2]),yg,"white",23,2.88,purple,.94)
 pt(xg(gg[,1]),yg,blue,21,2.49,navy,.51)
 rt(122.87,yg,sprintf("%.2f",gg[,1]),6.86,ink,c(rep(1,5),2))
 ax(xg(20),xg(50),140.5,xg(seq(20,50,5)),seq(20,50,5),expression(MSE~(10^{-3})))
 # Measured donors with the proper pairing. Clipped to plotting area only beyond enclosing ticks.
 u=readD("F3_swap")
 stopifnot(nrow(u)==n,n==22,!anyDuplicated(u$unit),min(u$correct,u$reversed)>.015,max(u$correct,u$reversed)<.12)

 # Each connector joins the two measurements for a single donor. Packing is
 # horizontal only. Neither the ordinate nor the pairing is jittered.
 mh=data.frame(v=1000*c(mean(u$correct),mean(u$reversed)),x=c(.774,2.226))
 pair=data.frame(v=1000*u$correct,vend=1000*u$reversed)
 pair$x=1+swarm(pair$v*.307,1.2,2.85)/23
 pair$xend=2+swarm(pair$vend*.307,1.2,2.85)/23
 loc=data.frame(x=c(pair$x,pair$xend),v=c(pair$v,pair$vend),id=rep(c("Matched","Swapped"),each=n))
 p=ggplot()+
  annotate("rect",xmin=1.5,xmax=2.34,ymin=15,ymax=120,fill=alpha(fog19,.6))+
  geom_segment(data=pair,aes(x=x,xend=xend,y=v,yend=vend),colour=alpha("#637B95",.53),linewidth=.24)+
  geom_point(data=loc,aes(x=x,y=v,fill=id,colour=id,shape=id),size=1.17,stroke=.18)+
  geom_segment(data=mh,aes(x=x,xend=c(1.14,1.86),y=v,yend=v),colour=focus19,linewidth=.33)+
  geom_point(data=mh,aes(x=x,y=v),fill=focus19,colour="white",stroke=.26,shape=23,size=1.83)+
  scale_fill_manual(values=c(Matched=blue,Swapped=purple))+
  scale_colour_manual(values=c(Matched=navy,Swapped="#51417B"))+
  scale_shape_manual(values=c(Matched=21,Swapped=24))+
  scale_x_continuous(limits=c(.62,2.38),breaks=1:2,labels=c("Matched","Swapped"),expand=c(0,0))+
  scale_y_continuous(limits=c(9.5,125.5),breaks=seq(15,120,15),expand=c(0,0))+
  labs(y=expression(MSE~(10^{-3})),x=NULL)+scop_theme(grid="y")+
  theme(axis.text.x=element_text(size=6.84,margin=margin(t=2.5)),panel.ontop=FALSE)
 sw(148.9,101.05,"Mean",focus19,23,6.75,2.52,"white")
 place_panel19(p,139.16,103.12,37.38,37.38)
 ln(1,150.2,177,150.2,rule)
 headp(.5,154.5,'i')
 rect(37.7,153.54,4.2,1.97,blue)
 txt(43.15,154.54,'Shared across omissions',6.8)
 rect(81.1,153.54,4.2,1.97,orange)
 txt(86.55,154.54,'Difference between omissions',6.8)
 sw(131.1,154.47,"Total",focus19,23,6.8,2.57,"white")

 # Same denominator for both pieces of each donor's reduction.
 a=100*t$common/t$omission_base;b=100*t$direction/t$omission_base
 stopifnot(max(abs(a+b-100*(1-t$omission/t$omission_base)))<1e-9)
 xp=seq(17.8,173.6,length.out=n)
 yp=txmap(-7.75,32,178.98,158.1)
 gy(yp(c(-5,10,20,30)),14.74,176.75)
 for(k in seq_len(n)){

   rect(xp[k]-2.42,pmin(yp(0),yp(a[k])),2.24,abs(yp(0)-yp(a[k])),blue)
   rect(xp[k]+.18,pmin(yp(0),yp(b[k])),2.24,abs(yp(0)-yp(b[k])),orange)
 }
 ln(14,yp(0),176.85,yp(0),subink,.66)
 pt(xp,yp(a+b),focus19,23,2.63,"white",.51)
 ay(14,158.1,178.98,yp(c(-5,0,10,20,30)),c(-5,0,10,20,30),"MSE gain (%)",9.15)
 ax(14,176.85,178.98,xp,1:22,'Donor',6.38,6.88)
}
