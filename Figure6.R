rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(ggplot2)

#Figure 6B-D
dir.create("output",showWarnings=FALSE)
save_panel <- function(p,id,w,h){
  print(p)
  for(e in c("svg","pdf")) ggsave(paste0("output/Figure6",id,".",e),p,width=w,height=h,units="cm",
    device=if(e=="svg") svglite::svglite else cairo_pdf)
}
groups <- c("Both","Non","Syn")
labels <- c(Both="Both-clustered",Non="Non-clustered",Syn="dnSYN")

# 1. Figure 6B: continuous phenotypes and unadjusted HC3 P values
b <- read.csv("data/Figure6B_HC3.csv")
stopifnot(nrow(b)==10,!anyDuplicated(b$phenotype),all(table(b$panel,b$position)==1))
b$panel <- factor(b$panel,levels=c("Social and repetitive behaviors","Motor and adaptive functioning"))
b$txt <- ifelse(is.na(b$p_raw),"NT",ifelse(b$p_raw<.001,"P < 0.001",sprintf("P = %.3f",b$p_raw)))
lim <- max(.2,ceiling(10*abs(b$beta))/10,na.rm=TRUE)

p <- ggplot(b,aes(position,1))+
  geom_tile(aes(fill=beta),width=.88,height=.48)+
  geom_text(aes(label=txt),size=3.1)+geom_text(aes(y=.56,label=label),size=3)+
  facet_wrap(~panel,ncol=1)+
  scale_fill_gradient2(low="#4C83A8",mid="white",high="#B23F36",
                       limits=c(-lim,lim),name="Standardized β")+
  coord_cartesian(xlim=c(.4,5.6),ylim=c(.3,1.4))+theme_void(11)+
  theme(strip.text=element_text(face="bold"),plot.margin=margin(6,6,6,6))
save_panel(p,"B_continuous",23,14)

# 2. Figure 6C: cognitive score categories
d <- read.csv("data/Figure6C_cognitive.csv",fileEncoding="UTF-8")
stopifnot(setequal(d$group,groups),setequal(d$rank,1:10),all(table(d$group,d$rank)==1),
  all(d$n>=0),all(ave(d$n,d$group,FUN=sum)==d$n_valid),length(unique(d$p_omnibus_raw))==1)

d$group <- factor(d$group,groups)
d$category <- factor(d$label,levels=unique(d$label[order(d$rank)]))
stopifnot(nlevels(d$category)==10,all(as.integer(d$category)==d$rank))

# BH-adjusted two-sided Wald test, Both vs. dnSYN, Table S19 (21b)
q <- 0.027772375

p <- ggplot(d,aes(group,n,fill=category))+
  geom_col(position="fill",width=.71,color="white",linewidth=.25)+
  scale_fill_manual(values=colorRampPalette(c("#B23F36","#EACFC9","#A6C5DA","#4C83A8"))(10),drop=FALSE)+
  scale_x_discrete(labels=labels)+scale_y_continuous(labels=scales::percent,expand=c(0,0))+
  labs(x=NULL,y="Proportion",fill="Cognitive score",
       subtitle=sprintf("Both-clustered vs. dnSYN, FDR-adjusted P = %.3f",q))+
  theme_classic(10)+theme(legend.position="top")+guides(fill=guide_legend(nrow=2,byrow=TRUE))
save_panel(p,"C_cognitive",15,12)

# 3. Figure 6D: cumulative attainment of crawling
k <- read.csv("data/Figure6D_KM.csv")
p0 <- unique(k$p_Cox_omnibus_raw)
k <- k[order(k$group,k$month),]

stopifnot(length(p0)==1,is.finite(p0),setequal(k$group,groups),!anyDuplicated(k[c("group","month")]),
  all(k$attained>=0 & k$attained<=1),
  all(vapply(split(k$attained,k$group),function(v) all(diff(v)>=-1e-10),logical(1))))

k$group <- factor(k$group,groups)
p <- ggplot(k,aes(month,attained,color=group))+
  geom_step(linewidth=.9)+
  scale_color_manual(values=c(Both="#B23F36",Non="#4C83A8",Syn="#474554"),labels=labels)+
  scale_x_continuous(breaks=seq(0,36,6))+scale_y_continuous(labels=scales::percent)+
  labs(x="Age (months)",y="Cumulative attainment",color=NULL,
       subtitle=sprintf("Crawling, overall Wald P = %.3f",p0))+
  theme_classic(10)+theme(legend.position="top")
save_panel(p,"D_crawl",15,12)
