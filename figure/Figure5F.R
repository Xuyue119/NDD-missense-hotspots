rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(ggplot2)

#Figure 5F
dir.create("output",showWarnings=FALSE)

# 1. Fisher's combined P values across seven structural dimensions
d <- read.csv("data/Figure5F_dimension.csv")
stopifnot(nrow(d)==7,!anyDuplicated(d$Dimension),all(d$P_adj>0 & d$P_adj<=1),
          max(abs(p.adjust(d$P_combined,"BH")-d$P_adj))<1e-8)

d$x <- -log10(d$P_adj)
d$stars <- cut(d$P_adj,c(0,.001,.01,.05,Inf),c("***","**","*",""),right=FALSE)
d$y <- reorder(gsub("_"," ",d$Dimension),d$x)

# 2. Dimension-level evidence
p <- ggplot(d,aes(x,y))+
  geom_vline(xintercept=-log10(.05),linetype=2,color="grey45")+
  geom_segment(aes(x=0,xend=x,yend=y),linewidth=1,color="grey70")+
  geom_point(size=3,color="grey50")+geom_text(aes(label=stars),nudge_y=.2)+
  labs(x=expression(-log[10]("FDR-adjusted P")),y=NULL)+theme_classic(10)

print(p)
for(e in c("svg","pdf")) ggsave(paste0("output/Figure_Seven_Dimension_Integrated_Evidence.",e),
                                 p,width=14,height=9,units="cm")
