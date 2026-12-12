source("style.R")
source("drawing.R")
width_mm<-160
H<-120
# The geometry is illustrative. No numerical values represent measurements.
receiver<-function(cx,cy){
  a=seq(0,2*pi,length.out=260)
  radius=1+.10*sin(4*a+.2)+.07*cos(7*a)+.034*sin(11*a)
  fx=26*radius*cos(a);fy=21*radius*sin(a)
  for(z in c(1,.965)){
    grid.polygon(mm(cx+fx*z),mm(H-cy+fy*z),gp=gp(fill=if(z==1)"#B2D8EA" else "#EBF6FB",col=if(z==1)"#427A99" else "#8CBED7",lwd=if(z==1)1.3 else .68))
  }
  for(i in 1:5){
    t=(i*47+10)+(0:14)
    polyline(cx+fx[t]*.88,cy-fy[t]*.88,"#96C6DF",1.1)
  }
  gaussian(cx+3,cy-7,18,10,"#DAD9EE","#777CA8")
  t=seq(0,2*pi,length.out=120)
  polyline(cx+3+4*cos(t)+sin(3*t),cy-7+1.8*sin(2*t),"#9195BD",1.05)
  for(i in 1:3){
    xx=seq(-9,12,length.out=61)
    yy=sin(xx*.59)*1.1+cy+4*i-2
    polyline(cx+xx[1:31],yy[1:31],c_picn_d,1.88)
    polyline(cx+xx[31:61],yy[31:61],f1_coral,1.88)
    for(j in seq(6,55,by=8))ln(cx+xx[j],yy[j],cx+xx[j]+.28,yy[j]-.83,mid,.7)
  }
  for(i in 1:3)oval(cx-11+i,cy-11+i*1.6,1,1,"#89B6CC")
}
draw_ga<-function(){
 rect_g(0,0,width_mm,H,white)
 tx(6,8,"PRIES",21,c_picn_d,TRUE)
 tx(6,16,"Predicting cellular responses to signaling interventions",11.4,ink,TRUE)
 tx(154,8,"Schematic",8.6,mid,FALSE,"right")
 ln(6,21,154,21,rule_c,.8)
 tx(20,28,"Perturbations",10,ink,TRUE,"center")
 tx(69,28,"Joint response model",10,ink,TRUE,"center")
 tx(126.5,28,"Receiver cell",10,ink,TRUE,"center")
 dish(20,40,26,FALSE);tx(20,50.5,"Control",8.7,ink,FALSE,"center")
 dish(20,61,26,TRUE);tx(20,71,"Ligand stimulation",8.7,ink,FALSE,"center")
 ln(34.5,41,38,41,mid,.88);ln(34.5,62,38,62,mid,.88);ln(38,41,38,62,mid,.88)
 arr(38,51.5,44,51.5,mid,1.15)
 response_grid(46,37.5,25,28);tx(58.5,70.8,"Reference Q",8.5,ink,FALSE,"center")
 tx(75,51.5,"×",13,mid,TRUE,"center")
 for(i in 1:4){y=41.5+(i-1)*6.5;ln(79,y,91,y,g_md,1.2);oval(79+c(9,4,6,2)[i],y,3,3,c(c_picn,f2_navy,f2_mint,f1_coral)[i],ink,.45)}
 tx(85,70.8,"Weights",8.5,ink,FALSE,"center")
 arr(93,52,99,52,mid,1.2)
 receiver(126.5,55)
 tx(25,78.8,"Known receptor state",8.9,ink,TRUE,"center")
 receptor(14,90,1.65,FALSE)
 oval(14,84.5,2.6,2.6,f4_emr,"#266D57",.5)
 receptor(34,90,1.65,TRUE)
 tx(14,99,"Intact",8.3,ink,FALSE,"center")
 tx(34,99,"Loss",8.3,ink,FALSE,"center")
 ln(42,90,74.5,90,mid,.8,2);arr(74.5,90,74.5,58,mid,.8)
 tx(49.5,95,"Optional",7.8,mid,FALSE,"center")
 ln(128,80,128,84,c_picn_d,1.1);ln(105,84,142,84,c_picn_d,.94)
 arr(105,84,105,89,c_picn_d,.9);arr(142,84,142,89,c_picn_d,.9)
 signal(86,99,response_bars,36,7.6,3.3)
 rankbar(132,92,24,5.1)
 tx(104,113,"Predicted gene changes",9.2,ink,TRUE,"center")
 tx(142,113,"Signal ranks",9.2,ink,TRUE,"center")
}
for(ext in formats){
 f=file.path(OUT_ROOT,"figures",paste0("Graphical_abstract.",ext))
 switch(ext,pdf=cairo_pdf(f,width=160/25.4,height=120/25.4,family="Arial"),
 svg=svglite::svglite(f,width=160/25.4,height=120/25.4,system_fonts=list(sans="Arial")),
 png=ragg::agg_png(f,width=160,height=120,units="mm",res=600,background="white"))
 tryCatch({grid.newpage();draw_ga()},finally=dev.off())
}
