source("panels2.R")
source("alignment.R")

# Paired Top-1 forest (strong comparators first)
pj_df$lbl <- factor(sub("LOSO Top-1: PICN - ", "", pj_df$comparison, fixed = TRUE),
                    levels = rev(c("OLS", "NNLS+L2", "NicheNet v2", "Independent")))
p_j <- ggplot(pj_df, aes(mean * 100, lbl)) +
  geom_vline(xintercept = 0, linewidth = 0.34, colour = g_dk, linetype = "dashed") +
  geom_errorbar(aes(xmin = ci_lo * 100, xmax = ci_hi * 100, colour = sig),
                width = 0.24, linewidth = 0.62, orientation = "y") +
  geom_point(aes(colour = sig), size = 2.0) +
  geom_text(aes(x = ci_hi * 100 + 1.20, label = sprintf("%+.2f", mean * 100)),
            hjust = 0, size = 2.30, family = "Arial", colour = ink) +
  scale_colour_manual(values = c("TRUE" = c_picn_d, "FALSE" = g_dk)) +
  scale_x_continuous(limits = c(-3, 24.5), breaks = c(0, 5, 10, 15, 20)) +
  labs(x = "Top-1 difference (pp)", y = NULL) +
  theme_nature(7.4)

# Deterministic external labels; the clustered joint solvers share a label column.
# The two isolated leaders use right angles; their positions never enter the estimator.
coords <- data.frame(label=c("PRIES","NNLS+L2","LASSO","OLS","Elastic Net","Independent"),
                     elbow=c(.174,.176,.179,.140,.162,.320445),
                     ly=c(63.5,61.15,58.85,54,56.5,50.6),
                     end=c(.194,.194,.194,.194,.194,.320445))
a2 <- merge(sol_p, coords, by="label", sort=FALSE, suffixes=c(".v2",""))
stopifnot(nrow(a2)==6)
a2$lx <- ifelse(a2$label=="Independent",.326,.198)
a2$hj <- as.numeric(a2$label=="Independent")
a2$elbow[a2$label=="Independent"] <- a2$mean_mse[a2$label=="Independent"]
a2$elbow[a2$label=="OLS"] <- a2$mean_mse[a2$label=="OLS"]
a2$elbow[a2$label=="Elastic Net"] <- a2$mean_mse[a2$label=="Elastic Net"]
# Independent has its own short vertical leader clear of the rank-only line.
a2$end[a2$label=="Independent"] <- a2$mean_mse[a2$label=="Independent"]
a2$ly[a2$label=="Independent"] <- 51.25
p_e <- ggplot(a2,aes(mean_mse,top1*100,fill=label)) +
  geom_hline(yintercept=sol_s$top1[sol_s$method=="NicheNet_v2"]*100,linetype="dashed",colour=g_dk,linewidth=.31) +
  annotate("text",x=.132,y=46.1,label="NicheNet v2 (rank only)",hjust=0,family="Arial",size=2.4,colour=mid) +
  geom_segment(aes(xend=elbow,yend=ly),colour="#839CAA",linewidth=.23) +
  geom_segment(data=subset(a2,label!="Independent"),aes(x=elbow,y=ly,xend=end,yend=ly),colour="#839CAA",linewidth=.23) +
  geom_point(aes(size=ifelse(label=="PRIES",2.5,1.75)),shape=21,colour=ink,stroke=.23) +
  scale_size_identity()+scale_fill_manual(values=pal) +
  geom_label(aes(x=lx,y=ly,label=label,hjust=hj,fontface=ifelse(label=="PRIES","bold","plain")),
             fill="white",linewidth=0,label.padding=mm(.14),size=2.45,family="Arial",colour=ink) +
  scale_x_continuous(breaks=c(.15,.20,.25,.30))+
  coord_cartesian(xlim=c(.13,.333),ylim=c(45,64.6))+
  labs(x="Held-out response MSE",y="Top-1 (%)")+theme_nature(7.6)

# True 1:1 square PRIES vs NicheNet v2 with compact inset legend
p_f2 <- p_f +
  scale_fill_manual(values = c("PRIES" = c_picn, "Tie" = c_sage, "NicheNet" = g_lt), name = NULL) +
  theme_nature(7.3) +
  theme(legend.position = c(0.77, 0.22),
        legend.key.size = mm(2.1),
        legend.text = element_text(size = 6.75))

# 23-cytokine forest (Warm Sand -> Deep Steel-Teal ramp)
p_a2 <- p_a +
  scale_fill_gradientn(colours = pal_f2_dot, limits = range(ta_lig$median_r_fixed), name = "Med. r",
                       guide = guide_colorbar(display = "rectangles", nbin = 72,
                                              barheight = mm(1.7), barwidth = mm(18),
                                              frame.colour = NA, ticks.colour = ink)) +
  theme_nature(7.3) +
  theme(axis.text.y = element_text(size = 6.95),
        legend.position = "top", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = mm(0.4))

# Upright specificity bars
p_b2 <- p_b +
  scale_x_discrete(labels = c("Shuffle", "Wrong", "Zero")) +
  scale_fill_manual(values = c("vs Shuffled" = c_picn, "vs Wrong" = c_sage, "vs Zero" = c_ochre)) +
  labs(y = "Lower MSE (%)") +
  theme_nature(7.3) +
  theme(axis.text.x = element_text(size = 6.8))

# Upright correlation violins
p_g2 <- p_g +
  scale_y_continuous(breaks = c(-0.3, 0, 0.3, 0.6, 0.9)) +
  scale_fill_manual(values = c("Wrong\nligand" = g_md, "Fixed\nreference" = c_sage, "Conditional\nfit" = c_picn)) +
  theme_nature(7.3) +
  theme(axis.text.x = element_text(size = 6.9))

# Batch times on their measured linear scale. Independent is 1.7 ms and stays that short.
p_k <- ggplot(sc400,aes(runtime_ms,lab_f,fill=is_h)) +
  geom_col(width=.61,orientation="y") +
  geom_text(aes(label=sprintf("%.1f",runtime_ms)),hjust=-.16,size=2.35,family="Arial",colour=ink) +
  scale_fill_manual(values=c("TRUE"=c_picn,"FALSE"=g_md)) +
  scale_x_continuous(limits=c(0,max(sc400$runtime_ms)*1.36),breaks=0:4*100,expand=c(0,0)) +
  theme_nature(7.25) + theme(axis.text.y=element_text(size=6.8))+
  labs(x="Time per 20 queries (ms)",y=NULL)
savefig(2,163,function(){
  aligned(p_e,1,1,59,42.1,"a","Prediction and recovery")
  aligned(p_j,62,1,51,42.1,"b","Paired Top-1 differences")
  pane(p_d,115,1,62,51,"c","Overall performance")
  hline(53.5)
  aligned(p_a2,1,55,66.5,149.4,"d","Fixed-reference transfer")
  aligned(p_f2,69,55,52.5,96,"e","Recovery across cytokines",TRUE)
  aligned(p_b2,123.5,55,53.6,96,"f","Reference specificity")
  aligned(p_g2,69,108.4,49,149.4,"g","Held-out gene agreement")
  aligned(p_k,120.4,108.4,56.6,149.4,"h","Runtime (400 \u00d7 5,000)")
})
