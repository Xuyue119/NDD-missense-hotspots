rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(ggplot2)

#Figure 5E
dir.create("output",showWarnings=FALSE)

# 1. Read dRSA values and adjusted pairwise P values
d <- read.csv("data/Figure5E.dRSA_long.csv")
s <- read.csv("data/Figure5E.dRSA_stats.csv")
d$Group <- factor(d$Group,paste(c("Benign","Non-clustered","Both-clustered"),"variants"))

q <- c(s$Padj_Benign_Non,s$Padj_Benign_Both,s$Padj_Non_Both)
stopifnot(nrow(s)==1,!anyNA(d$Group),all(is.finite(d$Value)),all(q>=0 & q<=1))

# 2. Prepare significance annotations
h <- max(d$Value)
a <- data.frame(i=c(1,1,2),j=c(2,3,3),y=h*c(1.04,1.14,1.24),
  label=cut(q,c(0,.001,.01,.05,Inf),c("***","**","*",""),right=FALSE))
a <- a[q<.05,]

# 3. Non-clustered minus Both-clustered
p <- ggplot(d,aes(Group,Value,fill=Group))+
  geom_violin(trim=FALSE,color=NA,alpha=.85)+
  geom_boxplot(width=.12,outlier.shape=NA,alpha=.6)+
  scale_fill_manual(values=c("#999999","#4C83A8","#C75A35"))+
  geom_segment(data=a,aes(x=i,xend=j,y=y,yend=y),inherit.aes=FALSE)+
  geom_text(data=a,aes((i+j)/2,y+.035*h,label=label),inherit.aes=FALSE)+
  scale_x_discrete(labels=c("Benign","Non-clustered","Both-clustered"))+
  labs(x=NULL,y="Magnitude of dRSA",
       subtitle=sprintf("SMD (Non - Both) = %.3f (95%% CI %.3f to %.3f)",
                        s$SMD_Non_vs_Both,s$SMD_CI_L,s$SMD_CI_U))+
  theme_classic(10)+theme(legend.position="none")

print(p)
for(e in c("svg","pdf")) ggsave(paste0("output/Figure5E_dRSA_violin.",e),p,width=12,height=10,units="cm")
