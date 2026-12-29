rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(ggplot2)

#Figure 2B-E
dir.create("output",showWarnings=FALSE)
save_panel <- function(p,id,w=9,h=7.5){
  print(p)
  for(e in c("svg","pdf")) ggsave(paste0("output/Figure2",id,".",e),p,width=w,height=h,units="cm",
    device=if(e=="svg") svglite::svglite else cairo_pdf)
}
stars <- function(p) as.character(cut(p,c(0,.001,.01,.05,Inf),c("***","**","*",""),right=FALSE))
theme_set(theme_classic(10))

# 1. Figure 2B-C: rate ratios
b <- read.csv("data/Figure2_BC.csv",fileEncoding="UTF-8")
for(id in c("B","C")){
  z <- subset(b,Panel==id)
  lev <- if(id=="B") c("dnMIS","dnLGD","dnSYN") else c("CADD ≥30","25 ≤ CADD <30","20 ≤ CADD <25")
  stopifnot(nrow(z)==3,setequal(z$Category,lev),all(z$CI_low<=z$RR & z$RR<=z$CI_high))
  z$Category <- factor(z$Category,lev)
  p <- ggplot(z,aes(RR,Category))+
    geom_vline(xintercept=1,linetype=2,color="grey60")+
    geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation="y",width=.1)+
    geom_point(size=2)+geom_text(aes(label=stars(p_adj_BH)),nudge_y=.23,size=3)+
    labs(x="Rate ratio (proband/sibling)",y=NULL)
  save_panel(p,id,10,5)
}

# 2. Figure 2D: CADD PHRED score distributions
d <- subset(read.csv("data/FigureS2_Predictor_ECDF.csv"),Predictor=="CADD")
s <- read.csv("data/FigureS2_Plot_statistics.csv")
q <- s$p_adj_BH[s$Panel=="Figure2D"]
stopifnot(length(q)==1,is.finite(q),setequal(d$Group,c("Proband","Sibling")))

p <- ggplot(d,aes(Score,Cumulative_proportion,color=Group))+
  geom_step(linewidth=.75)+geom_vline(xintercept=c(20,30),linetype=2,color="grey55")+
  annotate("text",x=4,y=.94,label=stars(q))+
  scale_color_manual(values=c(Proband="#BF1D2D",Sibling="#3D549D"))+
  labs(x="CADD PHRED score",y="Cumulative proportion",color=NULL)+theme(legend.position="top")
save_panel(p,"D")

# 3. Figure 2E: gene-level median CADD PHRED scores
g <- read.csv("data/Figure2E_gene_CADD.csv")
g$Category <- factor(g$Category,c("1","2","3","4+"))
z <- subset(s,Panel=="Figure2E")
z <- z[match(c("1 vs 2","1 vs 3","1 vs 4+"),z$Comparison),]
stopifnot(!anyNA(g),all(is.finite(z$p_adj_BH)))

h <- max(40,g$CADD_median)
a <- subset(data.frame(x=2:4,y=h+c(1,3.5,6),label=stars(z$p_adj_BH)),nzchar(label))

p <- ggplot(g,aes(Category,CADD_median,fill=Category))+
  geom_violin(trim=FALSE,width=.85)+geom_boxplot(width=.14,outlier.shape=NA,fill="white")+
  geom_segment(data=a,aes(x=1,xend=x,y=y,yend=y),inherit.aes=FALSE)+
  geom_text(data=a,aes((1+x)/2,y+.8,label=label),inherit.aes=FALSE)+
  scale_fill_manual(values=c("#D9D9D9","#BDBDBD","#969696","#737373"))+
  coord_cartesian(ylim=c(0,h+8))+
  labs(x="Number of dnMIS variants per gene",y="Median CADD PHRED score per gene")+
  theme(legend.position="none")
save_panel(p,"E")
