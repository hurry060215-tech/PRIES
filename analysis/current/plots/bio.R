# The three example endpoints always use display ID D01, the first query in the frozen order.
g1=new.env(parent=globalenv());sys.source("scripts/gemini_art.R",g1)
oval=function(x,y,w,h,col,stroke=NA,th=.6,rot=0)g1$oval_mm(x,y,w,h,col,stroke,th,rot)
sig=function(x,y,id,scale=1){
 if(id==1)ball(x,y,blue,1*scale,navy) else pt(x,y,orange,24,3.3*scale,"#9D521E",.72)
}
culture=function(x,y,arm=0,w=14){
  s=w/16;t=if(arm==0)"#EAF2F8" else if(arm==1)"#DDF3FD" else if(arm==2)"#FFF0DB" else "#EBE7F8"
  oval(x,y+2.2*s,w,5.6*s,t,subink)
  rect(x-w/2,y,w,2.2*s,t)
  ln(x-w/2,y,x-w/2,y+2.2*s,subink);ln(x+w/2,y,x+w/2,y+2.2*s,subink)
  oval(x,y,w,5.6*s,"#FEFFFF",ink)
  oval(x,y+.2*s,w-.8*s,4.45*s,t,"#A6C1CE",.38)
  for(a in list(c(-3.1,-.45,0.32),c(.1,1,.2),c(3.2,-.42,-.3))){
    i=x+s*a[1];j=y+s*a[2]; z=seq(-1,1,length.out=30)
    zz=c(z,rev(z));hh=c(1-z^2,-rev(1-z^2))
    poly(i+2.5*s*zz,j-.55*s*(hh+.62*sin(zz*3)+zz*a[3]),"#8DC9C5","#317985",.39)
    oval(i,j,1.34*s,.71*s,"#4671A6",NA,0,18)
  }
  if(arm>0) for(h in 1:3) sig(x+c(-3,0,3)[h]*s,y-s*c(3.3,4.6,3.1)[h],if(arm==3)c(1,2,1)[h] else arm,.83*s)
}
querier=function(x,y,s=1){
 # Broad cytoplasm with tapered ends, nucleus, chromatin and intracellular RNA.
 t=seq(-pi,pi,length.out=220)
 u=cos(t);v=sin(t)
 xx=15*u+.35*sin(5*t);yy=-2.85*u+v*(6.1+2.55*(1-u^2)+.35*cos(4*t))+.85*sin(3*t+.7)
 poly(x+xx*1.04*s,y+yy*1.085*s,"#E7F6F3")
 poly(x+xx*s,y+yy*s,"#E0F5F2","#227F84",.96)
 poly(x+xx*.952*s,y+yy*.929*s,"#EDF9F7","#7BB7BD",.43)
 oval(x-1*s,y+.04*s,11*s,8.1*s,"#CECFF2",purple,.72,17)
 oval(x-1*s,y+.04*s,10.15*s,7.2*s,"#DCDFF6","#A8ADE3",.44,17)
 oval(x-3.2*s,y+.76*s,2.4*s,2.15*s,purple)
 tt=seq(0,6.28,length.out=88)
 path(x+s*(-.45+2.25*cos(tt)+.52*sin(6*tt)),y+s*(-.2+1.6*sin(tt)+.56*cos(7*tt)),alpha(purple,.61),.7)
 for(i in 0:2){
   xx=seq(0,5.2-.4*i,length.out=64);x1=x+(5.3+xx-.55*i)*s;y1=y+s*(-2.2+i*2.3-.36*xx-.49*sin(xx*2))
   path(x1,y1,navy,.82);id=seq(4,61,by=9)
   ln(x1[id],y1[id],x1[id]+.14*s,y1[id]+.55*s,if(i==2)orange else mint,.72)
 }
 for(i in 0:3)curve4(x+s*c(-11,-8.4,-9,-6.3),y+s*(c(1.3,1.5,-2,-2.4)+i*.96),"#7CBAB6",1.15,len=.3)
 for(i in 0:3) dot_mm(x+c(-7,1,5,-1.9)[i+1]*s,y+c(4.8,5,-5.7,6)[i+1]*s,.34*s,"#74C7BB")
 for(i in 1:2){
  dx=c(-6.3,4.8)[i];dy=c(-6.9,-9.6)[i]
  g1$receptor_mm(x+dx*s,y+dy*s,90,.89*s,if(i==1)navy else tawny)
  sig(x+dx*s,y+dy*s-3.15*s,i,.93*s)
 }
}
mini=function(x,y,mat,w,h,lim=2){
 bx=ncol(mat);by=nrow(mat)
 rect(x+rep(0:(bx-1),each=by)*w/bx,y+rep(0:(by-1),bx)*h/by,w/bx-.12,h/by-.12,eff_colour(as.vector(mat),lim))
 rect(x,y,w-.12,h-.12,NA,"#95A8BD",.38)
}
