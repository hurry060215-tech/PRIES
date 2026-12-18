# Both routes start from the same collection of measured profiles.
# The fixed branch uses unscaled averages. Only the lower branch sees query data.
rbox19=function(x,y,w,h,r=1.6,fill="white",col=NA,lw=.55,lt=1){
 grid.roundrect(mm(x),top(y),mm(w),mm(h),r=unit(r,"mm"),just=c("left","top"),
   gp=gpar(fill=fill,col=col,lwd=lw,lty=lt))
}
draw_framework=function(){
 headp(.55,3.0,"a")
 # Upper fixed-reference swimlane: cohesive rounded band.
 rbox19(45.2,.55,132.0,18.1,2.0,"#F4F7FB","#D5E0EC",.55)
 y=c(11.7,26.2,40.65,55.1)
 g17_dish(9.2,y[1],13.6,integer(0),"#EBF1F4","#DCE7ED",TRUE)
 for(i in 1:3)g17_dish(9.2,y[i+1],13.6,i,c("#E5F3FD","#FFF3E6","#DFF4EB")[i],c("#CBE8F8","#FEDFBA","#B4E5D4")[i],TRUE)
 ct(9.56,17.86,"Control",6.94)
 ct(9.56,y[-1]+6.08,c("A","B","C"),6.91,ink,2)
 for(yi in y)straight(17.65,yi+.6,19.2,yi+.6,subink,.72,FALSE)
 straight(19.2,min(y)+.6,19.2,max(y)+.6,subink,.72,FALSE)
 straight(19.2,34.3,23.15,34.3)
 q=cbind(c(1.55,1.1,-1.05,-.42,.8,-1.02,.42,.55),
         c(-.45,-1.5,.73,1.53,-1.46,.51,.91,-.05),
         c(-.44,.98,-.76,.37,.8,-.26,-1.15,1.51))
 v=cbind(c(.51,.35,-.27,-.8,.6,.25,-.55,.23),c(-.44,.62,.37,-.21,.59,-.82,.39,-.22),c(-.55,.23,.31,-.29,-.7,.24,.64,-.33))
 r=v[,rep(1:3,each=2)]*rep(rep(c(1,-1),each=8),3)
 t=q[,rep(1:3,each=2)]+r
 scale0=sqrt(colSums(t[1:4,]^2));t=t/rep(scale0,each=8)*median(scale0)
 unscaled=t*rep(c(.77,1.25,1.08,.82,1.1,.72),each=8)
 membership=rep(1:3,each=2)
 q=unname(sapply(1:3,function(i)rowMeans(t[,membership==i])))
 q0=unname(sapply(1:3,function(i)rowMeans(unscaled[,membership==i])))
 r=t-q[,membership]
 stopifnot(max(abs(r[,seq(1,5,2)]+r[,seq(2,6,2)]))<1e-12)
 xx=23.78;cw=2.53
 for(i in 1:6)g17_signal(xx+(i-.5)*cw,17.42,membership[i],.78)
 mini(xx,20,unscaled,6*cw,28.64,2)
 for(i in c(2,4))ln(xx+cw*i,20,xx+cw*i,48.64,"white",1.0)
 rect(xx,20,6*cw,28.64,NA,"#7E95AA",.52)
 ln(xx-.4,34.32,xx+6*cw+.4,34.32,ink,.55,2)
 ct(xx+3*cw,52.25,"Profiles",7.01,ink,2)
 straight(39.36,34.3,42.92,34.3,ink,.92,FALSE)
 # Fixed prediction route. Two specified contrasts have signed unit weights.
 ortho(c(42.92,42.92,49.74),c(34.3,8.7,8.7),ink,.96)
 mini(50.35,2.2,q0,12.13,12.6,2)
 rect(50.35,2.2,12.13,12.6,NA,"#7E95AA",.48)
 ct(56.42,16.95,"Unscaled means",6.57)
 for(k in 0:2) rect(50.35+4.043*k,1.16,3.92,.58,c(blue,orange,mint)[k+1])
 straight(63.04,8.7,72.45,8.7,ink,.95)
 rbox19(73.65,5.02,29.55,8.04,1.6,"#D8E2EE",NA,0)
 rbox19(73.25,4.68,29.55,8.04,1.6,"#FFFFFF",axis19,.78)
 ct(88.02,8.7,"Fixed weights",7.41,ink,2)
 straight(102.82,8.7,110.65,8.7,ink,.96,FALSE)
 straight(110.65,4.95,110.65,12.55,ink,.96,FALSE)
 for(k in 1:2){
   yy=c(4.95,12.55)[k];straight(110.65,yy,116.8,yy)
   ct(125.0,yy,c("A + B","Omit A")[k],7.02,ink,2)
   z=if(k==1)q0[,1]+q0[,2] else -q0[,1]
   rect(134.1+(0:7)*5.06,yy-2.38,4.92,4.76,eff_colour(z,2))
   rect(134.1,yy-2.38,40.34,4.76,NA,"#9EB2C5",.48)
 }
 ln(45.5,20.05,176.8,20.05,grid19,.56)
 # The fitted branch uses means and deviations from training profiles after block scaling.
 ortho(c(42.92,42.92,49.74),c(34.3,30.2,30.2),ink,.98)
 ortho(c(42.92,42.92,47.38),c(34.3,54.4,54.4),ink,.98)
 for(i in 1:3)g17_signal(50.35+(i-.5)*4.05,22.45,i,.72)
 mini(50.35,24.2,q,12.13,12.2,1.9)
 rect(50.35,24.2,12.13,12.2,NA,"#4B7A9E",.52)
 ln(50.0,30.3,62.83,30.3,ink,.52,2)
 ct(56.42,39.25,'Scaled means Q',6.58,ink,2)
 mini(47.99,47.35,r,16.86,14.2,1.22)
 for(i in c(2,4))ln(47.99+i*(16.86/6),47.35,47.99+i*(16.86/6),61.55,"white",.85)
 rect(47.99,47.35,16.86,14.2,NA,"#3E8B84",.52)
 ln(47.65,54.45,65.2,54.45,ink,.52,2)
 for(i in 1:3)rect(48.0+(i-1)*5.62,46.22,5.49,.62,c(blue,orange,mint)[i])
 ct(56.47,64.55,"Deviations R",6.85,ink,2)
 # Orthogonal input rails from fit-gene half of Q and from R into Joint fit.
 ortho(c(63.0,102.75,102.75),c(26.4,26.4,37.35),navy,1.02)
 ortho(c(65.35,102.75,102.75),c(58.45,58.45,47.25),sea,1.02)
 g17_receiver_cell(74.25,41.65,.785)
 ct(74.23,52.75,"Query",7.05,ink,2)
 straight(83.95,42.15,86.45,42.15,ink,.86,TRUE,1.0)
 mini(87.01,37.9,matrix(c(1.4,-1.26,.42,.7)),3.27,8.48,1.6)
 rect(87.01,37.9,3.27,8.48,NA,"#4A627A",.48)
 ct(88.67,34.75,"Observed",6.55)
 ln(86.56,47.2,90.77,47.2,faint,.50,2)
 rbox19(87.01,48.1,3.27,7.9,0.5,"#F5F8FB","#8A9FB2",.58,2)
 ct(88.65,52.05,"?",7.33,ink,2)
 rt(85.85,55.25,"Held out",6.41)
 straight(90.78,42.15,93.22,42.15,ink,.98,TRUE,1.15)
 # Sleek focal engine pill with soft shadow.
 rbox19(94.3,38.38,18.6,8.55,2.0,"#C9D7E5",NA,0)
 rbox19(93.82,37.95,18.6,8.55,2.0,"#1E3B5E","#142842",.65)
 ct(103.12,42.22,"Joint fit",7.48,"white",2)
 # Optional Z inside a clean subtle lavender pill.
 rbox19(69.8,60.35,33.6,6.55,1.4,"#F7F5FD","#CFC9EC",.52)
 zz=matrix(c(.1,.8,.45,.23,0,.4,.83,.11,.22,.15,.4,.67),nrow=3)
 rect(71.3+rep(0:3,each=3)*1.86,61.22+rep(0:2,4)*1.62,1.74,1.50,
    rseq(c(zz),1,c("#F3F2FB","#CAC9ED","#746EC2")))
 rect(71.3,61.22,4*1.86-.12,3*1.62-.12,NA,"#9B94D2",.42)
 txt(80.1,63.62,"Optional priors Z",6.52)
 ortho(c(103.5,109.25,109.25),c(63.62,63.62,47.25),purple,.90)
 # Three equal parallel readouts separated by crisp hairlines.
 straight(112.42,42.22,116.1,42.22,ink,1.02,FALSE)
 straight(116.1,26.6,116.1,60.1,ink,1.02,FALSE)
 for(yy in c(26.6,42.22,60.1))straight(116.1,yy,120.32,yy,ink,.98)
 ln(121.0,35.0,176.8,35.0,"#E2EAF1",.50)
 ln(121.0,52.05,176.8,52.05,"#E2EAF1",.50)
 # Lane 1: Held-out expression
 a=c(.72,-.82,-.53,1.34);b=c(.65,.28,-.72,-.72);z=a+b
 mini(121.24,22.35,matrix(a),3.63,8.5,1.6);rect(121.24,22.35,3.63,8.5,NA,"#7E95AA",.42)
 ct(127.0,26.55,"+",8.46,ink,2)
 mini(129.1,22.35,matrix(b),3.63,8.5,1.6);rect(129.1,22.35,3.63,8.5,NA,"#7E95AA",.42)
 ct(135.14,26.55,"=",8.46,ink,2)
 mini(137.53,22.35,matrix(z),3.63,8.5,1.6);rect(137.53,22.35,3.63,8.5,NA,"#4A627A",.52)
 ct(123.05,33.0,"S",6.49,ink,2);ct(130.95,33.0,"cD",6.49,ink,2)
 x=159.12
 ln(x,22.25,x,30.9,subink,.55)
 rect(x+pmin(z,0)*10.93,22.54+0:3*2.12,abs(z)*10.93,1.74,ifelse(z>0,"#D66654","#477FB9"))
 ct(x,33.2,"Held-out expression",6.82,ink,2)
 # Lane 2: Stimulus ranking
 yt=c(37.6,40.72,43.84,46.96)
 for(i in 1:4)g17_signal(124.37,yt[i],c(2,1,4,3)[i],.82)
 ln(139.04,36.25,139.04,48.25,subink,.62)
 rect(c(139.04,139.04,139.04,131),yt-.94,c(35.6,21.2,10.4,8.04),1.88,c(orange,blue,lilac,mint))
 ct(154.3,50.15,"Stimulus ranking",6.82,ink,2)
 # Lane 3: Parallel-culture omission
 g17_dish(127.65,60.15,12.15,c(1,2),'#E9F5F6','#CDEAEF',FALSE,TRUE)
 straight(134.82,60.15,138.46,60.15,ink,.89)
 g17_dish(145.52,60.15,12.13,2,'#FFF1E5','#FFE2CA',FALSE)
 straight(152.61,60.15,156.67,60.15,ink,.89)
 rect(158.06+0:3*4.15,57.82,4.02,4.62,eff_colour(c(-1.4,.74,-.71,.24),1.6))
 rect(158.06,57.82,4*4.15-.13,4.62,NA,"#7E95AA",.48)
 ct(127.65,66.15,"A + B",6.55);ct(145.52,66.15,"B only",6.55);ct(166.33,66.15,"Change",6.55,ink,2)
}
