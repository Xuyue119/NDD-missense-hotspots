rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(ggplot2)

dir.create("output",showWarnings=FALSE)

#Figure 5B-D
# 1. Export function
save_panel <- function(p,k,w,h){
  print(p)
  for(e in c("svg","pdf"))
    ggsave(paste0("output/Figure5",k,".",e),p,width=w,height=h,units="cm",device=if(e=="svg") svglite::svglite else cairo_pdf)
}

# 2. Figure 5B: standardized prediction score differences
f <- read.csv("data/Figure5B_forest.csv")
ord <- c("CADD_phred","REVEL_rankscore","MPC_rankscore","AlphaMissense_rankscore")
stopifnot(nrow(f)==4,setequal(f$Score,ord),max(abs(p.adjust(f$P_raw,"BH")-f$P_BH))<1e-8)
f <- f[match(ord,f$Score),]
f$y <- 4:1
f$stars <- cut(f$P_BH,c(0,.001,.01,.05,Inf),c("***","**","*",""),right=FALSE)

p <- ggplot(f,aes(Beta,y))+
  geom_vline(xintercept=0,linetype=2,color="grey60")+
  geom_segment(aes(x=CI_low,xend=CI_high,yend=y),color="#C75A35",linewidth=.7)+
  geom_point(color="#C75A35",size=2.6)+
  geom_text(aes(label=stars),nudge_y=.22)+
  scale_y_continuous(breaks=f$y,labels=f$Label,expand=expansion(add=.5))+
  labs(x="Standardized score difference (95% CI)\nBoth-clustered - Non-clustered",y=NULL)+
  theme_classic(10)
save_panel(p,"B",16,7)

# 3. Figure 5C-D: observed and expected proportions
o <- read.csv("data/Figure5CD_oe.csv")
groups <- c("Both","Non")
pal <- c(Both="#C75A35",Non="#4C83A8")

for(k in c("C","D")){
  metric <- if(k=="C") "CpG" else "UniProtKB active/binding"
  d <- subset(o,Metric==metric)
  stopifnot(nrow(d)==2,setequal(d$Group,groups),max(abs(d$Observed-100*d$Hits/d$N))<1e-6,
            length(unique(d$Fisher_P))==1,length(unique(d$OE_P))==1)
  d$Group <- factor(d$Group,groups)
  top <- max(d$Observed,d$Expected)
  d$y <- pmax(d$Observed,d$Expected)+.1*top

  p <- ggplot(d,aes(Group,Observed,fill=Group))+
    geom_col(width=.6)+
    geom_point(aes(y=Expected),shape=21,fill="white",size=3)+
    geom_text(aes(y=y,label=sprintf("%d/%d\n%.1f%%",Hits,N,Observed)),size=3)+
    scale_fill_manual(values=pal)+
    scale_x_discrete(labels=c(Both="Both-clustered",Non="Non-clustered"))+
    scale_y_continuous(limits=c(0,top*1.25),labels=function(x) paste0(x,"%"),expand=c(0,0))+
    labs(x=NULL,y=if(k=="C") "CpG proportion (%)" else "UniProtKB active/binding-site overlap (%)",
         subtitle=sprintf("Fisher's exact P = %.3f\nMonte Carlo P = %.3f",d$Fisher_P[1],d$OE_P[1]))+
    theme_classic(10)+theme(legend.position="none",plot.subtitle=element_text(hjust=.5))
  save_panel(p,k,11,10)
}
