rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(ggplot2)

#Figure S6C
dir.create("output",showWarnings=FALSE)

# 1. Exploratory HC3 comparisons
d <- read.csv("data/FigureS6C_HC3.csv")
ids <- c("scq_total","rbsr_total","rbsr_compulsive","rbsr_stereotyped","age_onset_mos")
stopifnot(nrow(d)==5,setequal(d$phenotype,ids))

d <- d[match(ids,d$phenotype),]
d$label <- factor(d$label,levels=rev(d$label))
d$txt <- ifelse(is.na(d$p_raw),"NT",ifelse(d$p_raw<.001,"P < 0.001",sprintf("P = %.3f",d$p_raw)))
lim <- max(.2,ceiling(10*abs(d$beta))/10,na.rm=TRUE)

# 2. Denovonear-clustered carriers are the reference group
p <- ggplot(d,aes("3D-CLUMP vs. Denovonear",label))+
  geom_tile(aes(fill=beta),height=.85,width=.95)+geom_text(aes(label=txt),size=3.1)+
  scale_x_discrete(position="top")+
  scale_fill_gradient2(low="#4C83A8",mid="white",high="#B23F36",
                       limits=c(-lim,lim),name="Standardized β")+
  labs(x=NULL,y=NULL)+theme_minimal(10)+theme(panel.grid=element_blank())

print(p)
for(e in c("svg","pdf")) ggsave(paste0("output/FigureS6C.",e),p,width=15,height=9,units="cm",
  device=if(e=="svg") svglite::svglite else cairo_pdf)
