# Physical baselines use the axis itself. Tick labels, legends and the x title are
# outside this height and can differ freely between neighbours.
baseplot <- function(p,x,y,w,base,square=FALSE) {
  g <- ggplotGrob(p + labs(title=NULL) + theme(plot.margin=margin(.9,1.8,.9,1.2)))
  panel <- subset(g$layout, grepl("^panel($|-)", name))
  stopifnot(length(unique(panel$b))==1L)
  b <- max(panel$b)
  after <- convertHeight(sum(g$heights[(b+1):length(g$heights)]),"mm",TRUE)
  before <- convertHeight(sum(g$heights[seq_len(min(panel$t)-1)]),"mm",TRUE)
  if(square) {
    stopifnot(nrow(panel)==1)
    occupied <- convertWidth(sum(g$widths[-panel$l]),"mm",TRUE)
    side <- min(base-y-before,w-occupied)
    stopifnot(side>15)
    x <- x + (w-side-occupied)/2
    w <- side+occupied
    y <- base-side-before
    g$respect <- FALSE
  }
  pushViewport(viewport(x=mm(x), y=mm(H-y), width=mm(w),height=mm(base-y+after),just=c("left","top")))
  grid.draw(g)
  popViewport()
  invisible(base+after)
}
aligned <- function(p,x,y,w,base,tag,title,square=FALSE) {
  mark(x,y+1.8,tag,title)
  baseplot(p,x,y+4.6,w,base,square)
}
