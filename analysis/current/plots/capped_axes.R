# PRIES, 178 mm. Source plot theme and physical units are shared by all plates.
# Installed thisplot 0.4.7 on the preparation machine predates the new function.
# This private snapshot is the upstream implementation from 5a9cf4e6aaeba02584a5d6c05a4778bf4ad50b3a.
has_tp <- nzchar(system.file(package="thisplot"))
tp19 <- new.env(parent = if(has_tp) asNamespace("thisplot") else baseenv())
tp19$`%||%` <- function(x, y) if (is.null(x)) y else x
sys.source("scripts/capped_thisplot.R", envir = tp19)
published19 <- tp19$theme_capped
capped_origin19 <- "pinned R/themes.R section"
if (has_tp && "theme_capped" %in% getNamespaceExports("thisplot")) {
  installed19 <- getExportedValue("thisplot","theme_capped")
  if(identical(body(installed19),body(published19),ignore.srcref=TRUE) &&
     identical(formals(installed19),formals(published19))) {
   published19 <- installed19
   capped_origin19 <- "matching installed export"
  }
}
ink="#162739";subink="#354961";faint="#889BAC";rule="#E4EAF0";tint="#F4F7FA"
strip19="#E9EEF3";grid19="#E1E8F0";axis19="#354961";fog19="#EEF2F6"
blue="#3569A8";navy="#234E82";sky="#94B6D8";ocean="#306CA7"
mint="#43A47F";sea="#00887E";sealt="#D5EDE7";gray="#8FA3B0";coral="#CB674A";red="#AF4438"
orange="#E59A3E";tawny="#AF5F14";gold="#E3A342";lilac="#9786C2";purple="#7966A8";rose="#A25392"
focus19="#CF0746";soft19="#FEF0F4";focusDark19="#9B1140"
a13=blue;a17=orange
cmap=c("PRIES"=focus19,"Mean ridge"=gray,"Scaled + PRESS"=sea,"Scaled ridge"=purple,"Profile ridge"=blue,
       "No calibration"=orange,"Uncalibrated"=orange,"Zero"="#CBD5E1","Mean OLS"=subink)
# Specific ggplots have fixed limits and breaks. Disable only automatic expansion to pretty() limits.
scop_theme=function(grid="both",cap_x="both",cap_y="both",discrete_axis="none"){
  list(published19(base_size=7.77,base_family="Arial",cap_x=cap_x,cap_y=cap_y,
        ink=ink,palette="slate",axis_color=axis19,grid_color=grid19,strip_fill=strip19,
        grid=grid,axis_linewidth=.26,grid_linewidth=.216,tick_length=2.5,
        discrete_axis=discrete_axis,enclose_limits=FALSE),
       ggplot2::theme(axis.text=ggplot2::element_text(size=6.72,colour=ink),axis.title=ggplot2::element_text(size=7.04,colour=ink),
        legend.position="none",plot.margin=ggplot2::margin(.36,.68,.48,.4,"mm")))
}
# The remaining charts are built directly with grid in mm. Match the theme,
# drawing continuous axis lines between the extreme labelled ticks, not the plot bounds.
axis_theme19=published19(base_size=7.77,base_family="Arial",palette="slate",ink=ink,
 axis_color=axis19,grid_color=grid19,axis_linewidth=.26,grid_linewidth=.216,tick_length=2.50,guides=FALSE)
stroke19=axis_theme19$axis.line$linewidth*ggplot2::.pt
gridstroke19=axis_theme19$panel.grid.major$linewidth*ggplot2::.pt
axis19=axis_theme19$axis.line$colour
tick19=as.numeric(axis_theme19$axis.ticks.length)*25.4/72.27
gx=function(at,y0,y1,lw=gridstroke19,co=grid19)ln(at,y0,at,y1,co,lw,1,"butt")
gy=function(at,x0,x1,lw=gridstroke19,co=grid19)ln(x0,at,x1,at,co,lw,1,"butt")
base19=function(x,y,u,v,lw=.74,co="#6C829A",lt=2)ln(x,y,u,v,co,lw,lt,"butt")
ax=function(x0,x1,y,at,labs,title=NULL,sz=6.64,dy=7.23,discrete=FALSE){
  stopifnot(all(is.finite(at)),length(labs)==length(at),length(at)>1,!anyDuplicated(at))
  ends=if(discrete)c(x0,x1) else range(at)
  ln(ends[1],y,ends[2],y,axis19,stroke19,1,"square")
  ln(at,y,at,y+tick19,axis19,stroke19*.86,1,"butt")
  ct(at,y+2.93,sg(labs),sz)
  if(!is.null(title))ct((x0+x1)/2,y+dy,title,7.04)
}
ay=function(x,y0,y1,at,labs,title=NULL,dx=9.1,sz=6.64){
  stopifnot(all(is.finite(at)),length(labs)==length(at),length(at)>1,!anyDuplicated(at))
  ln(x,min(at),x,max(at),axis19,stroke19,1,"square")
  ln(x-tick19,at,x,at,axis19,stroke19*.86,1,"butt")
  rt(x-1.57,at,sg(labs),sz)
  if(!is.null(title))ct(x-dx,(y1+y0)/2,title,7.04,rot=90)
}
# Continuously interpolated in Lab. The break at zero is common to both maps.
effect_palette=c("#285A90","#4E80B6","#83A7CC","#BDCFE2","#F6F7F9","#F4C9BE","#E69783","#D15B4B","#AC3337")
strip_heat19=function(x,y,w,h=3.72,s,size=6.82,fc=strip19){
 rect(x,y,w,h,fc)
 ct(x+w/2,y+h/2,s,size)
}
# Mark, fill, and thin outline for a reading that must also survive grayscale printing.
highmark=function(x,y,sz=2.74,fill=focus19,shape=23)pt(x,y,fill,shape,sz,"white",.56)

# Position an actual ggplot panel on physical axes shared with the neighbouring
# grid graphs. A theme added to a finished gtable would not change the guides.
place_panel19=function(p,x,y,w,h){
 g=ggplotGrob(p)
 ii=which(g$layout$name=='panel')
 stopifnot(length(ii)==1)
 col=g$layout$l[ii];row=g$layout$t[ii]
 left=convertWidth(sum(g$widths[seq_len(col-1)]),"mm",valueOnly=TRUE)
 above=convertHeight(sum(g$heights[seq_len(row-1)]),"mm",valueOnly=TRUE)
 g$widths[col]=mm(w); g$heights[row]=mm(h)
 ww=convertWidth(sum(g$widths),"mm",valueOnly=TRUE)
 hh=convertHeight(sum(g$heights),"mm",valueOnly=TRUE)
 pushViewport(viewport(x=mm(x-left),y=top(y-above),width=mm(ww),height=mm(hh),just=c("left","top")))
 grid.draw(g)
 popViewport()
}
