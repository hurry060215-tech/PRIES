# Shared orthogonal routes for the framework.
ortho=function(x,y,col=ink,w=.93,head=TRUE,tip=1.28){
 stopifnot(length(x)==length(y),all(diff(x)==0|diff(y)==0))
 grid.lines(mm(x),top(y),gp=gpar(linejoin="mitre",lineend="butt",col=col,fill=col,lwd=w),
   arrow=if(head)grid::arrow(length=mm(tip),type="closed",angle=24) else NULL)
}
straight=function(x1,y1,x2,y2,col=ink,w=.94,head=TRUE,tip=1.25)ortho(c(x1,x2),c(y1,y2),col,w,head,tip)
