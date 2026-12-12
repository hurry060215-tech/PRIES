source("style.R")
source("drawing.R")
# Separate environments preserve each original data role and prevent name collisions.
A<-new.env();B<-new.env();C<-new.env();D<-new.env()
for (i in 1:4) sys.source(sprintf("panels%d.R",i),envir=list(A,B,C,D)[[i]])
p_q <- B$p_c + theme(legend.position=c(.69,.72))
p_top <- B$p_h+theme(legend.position=c(.73,.29),legend.direction="horizontal")+
 guides(colour=guide_legend(nrow=3))
p_bub<-B$p_i+theme(legend.position="right",legend.margin=margin(0,0,0,0))
p_native<-C$p_h+coord_cartesian()+theme(axis.text.x=element_text(size=7.0),axis.text.y=element_text(size=7.2))
p_illustrative<-A$p_g+theme(legend.position="top",legend.direction="horizontal",legend.box.spacing=mm(0),legend.margin=margin(0,0,0,0),axis.text.y=element_text(size=7.0))
savefig_supp(4,207,function(){
 pane(p_illustrative,1,1,84.5,51,"a","Illustrative IL-13 responses")
 pane(p_q,90,1,87,51,"b","Reference averaging")
 pane(p_top,1,53,84.5,48,"c","Top-K ligand recovery")
 pane(p_bub,90,53,87,48,"d","Cytokine-level performance")
 pane(C$p_a,1,103,84.5,49,"e","Reference transfer across cohorts")
 pane(C$p_f,90,103,87,49,"f","Asthma-stratified references")
 pane(C$p_c,1,155,84.5,51,"g","Query-level response changes")
 pane(p_native,90,155,87,51,"h","Native-library Top-1 recovery")
})
gl<-D$gl_full
g<-aggregate(cbind(fit_Q,shuffled,zero,fixed_negative_Q)~arm,gl,mean)
g$A<-100*(g$fixed_negative_Q-g$zero)/g$zero
g$B<-tapply(100*(gl$fit_Q-gl$zero)/gl$zero,gl$arm,mean)[g$arm]
g$shuf<-tapply(100*(gl$shuffled-gl$zero)/gl$zero,gl$arm,mean)[g$arm]
g$lbl<-c("Areg to AS","Egfr to AS","Il33 to MG","ST2 to MG")
g$y<-rev(1:4)
stopifnot(identical(g$arm,c("CD11b","GFAP","IL33","ST2")))
a<-ggplot(g,aes(A,y))+geom_vline(xintercept=0,linewidth=.32,colour=g_dk)+
 geom_segment(aes(x=0,xend=A,yend=y),colour=f4_warn,linewidth=.85)+geom_point(colour=f4_warn,size=2.3)+
 geom_text(aes(label=sprintf("%+.1f",A)),hjust=-.12,size=2.35,colour=ink,family="Arial")+
 scale_y_continuous(limits=c(.5,4.5),breaks=NULL)+scale_x_continuous(expand=c(.04,0),limits=c(0,max(g$A)*1.5),breaks=c(0,400,800,1100))+
 theme_nature(7.7)+labs(y=NULL,x=expression(Delta*"MSE (%)"))
d<-rbind(data.frame(y=g$y+.10,v=g$B,method="PRIES"),data.frame(y=g$y-.10,v=g$shuf,method="Shuffled"))
b<-ggplot(d,aes(v,y,colour=method)) +geom_vline(xintercept=0,linewidth=.35,colour=mid,linetype=2)+
 geom_segment(aes(x=0,xend=v,yend=y),linewidth=.7)+geom_point(size=1.7)+
 geom_text(data=subset(d,method=="PRIES"),aes(label=sprintf("%.2f",v)),colour=ink,size=2.45,nudge_y=.25,family="Arial")+
 scale_y_continuous(limits=c(.5,4.5),breaks=NULL)+scale_x_continuous(limits=c(min(d$v)-.48,.38),breaks=c(-2,-1,0))+
 scale_colour_manual(values=c("PRIES"=c_picn_d,"Shuffled"=g_md))+
 theme_nature(7.7)+labs(y=NULL,x=expression(Delta*"MSE (%)"))
s5a<-D$p_b+theme(legend.position="top",legend.direction="horizontal",legend.margin=margin(0,0,0,0),legend.box.spacing=mm(.6))
savefig_supp(5,135,function(){
 pane(s5a,1,1,87,60,"a","Knockout response and direction")
 pane(D$p_f,90,1,87,60,"b","Response calibration")
 hline(63)
 mark(1,67,"c","Fixed and conditional tissue prediction")
 tx(176,67,"GSE200457  ·  3 libraries per arm",7.6,mid,FALSE,"right")
 tx(3,76,"Mean MSE",7.8,ink,TRUE)
 tx(111,76,"Fixed reference",7.8,ink,TRUE,"center")
 tx(155,76,"Conditional fit",7.8,ink,TRUE,"center")
 for(k in 1:4) {
    x=25+(k-1)*16
    tx(x+8,81,c("Zero","Fixed","Fitted","Shuffle")[k],7.5,ink,TRUE,"center")
    for(i in 1:4) {
       v=g[i,c("zero","fixed_negative_Q","fit_Q","shuffled")[k]]
       rect_g(x,84+9*(i-1),15.65,8.6,if(k==2)"#FCE8DF" else if(k==3)"#D7EDF7" else "#EFF2F4")
       tx(x+8,88+9*(i-1),sprintf("%.4f",v),7.5,ink,FALSE,"center")
    }
 }
 for(i in 1:4)tx(23,88+9*(i-1),g$lbl[i],7.5,ink,FALSE,"right")
 plotat(92,82,39,48,a);plotat(133,82,44,48,b)
 tx(111,81,"Arm mean ratio",7.2,mid,FALSE,"center")
 oval(137,81,1.6,1.6,c_picn_d);tx(139,81,"PRIES",7.15)
 oval(151,81,1.6,1.6,g_md);tx(153,81,"Shuffled",7.15)
 tx(155,132,"Mean of library ratios",7.1,mid,FALSE,"center")
})
