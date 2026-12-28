rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(ggplot2)
library(data.table)
library(Matrix)
library(Seurat)
library(dplyr)

dir.create("output",showWarnings=FALSE)
save_panel <- function(p,id,w,h){
  print(p)
  for(ext in c("svg","pdf")) ggsave(paste0("output/",id,".",ext),p,width=w,height=h,units="cm",
    device=if(ext=="svg") svglite::svglite else cairo_pdf)
}

#Figure 4A-C
# 1. Rate ratios and observed-to-expected ratios
cl <- c("Both-supported","Denovonear-supported","3D-CLUMP-supported")
norm <- function(x) sub("Dual-framework","Both",chartr("–","-",trimws(x)))
f <- read.csv("data/Figure4_forest.csv")
f$Category <- factor(norm(f$Category),levels=c(cl,"Overall"))
f$stars <- as.character(cut(f$FDR,c(0,.001,.01,.05,Inf),c("***","**","*",""),right=FALSE))

a <- subset(f,Panel=="A" & Category!="Overall")
b <- subset(f,Panel=="B")
stopifnot(!anyNA(f$Category),all(f$CI_low<=f$Estimate & f$Estimate<=f$CI_high),
  all(f$FDR>=0 & f$FDR<=1),nrow(a)==3,sum(a$N_genes)==115,nrow(b)==8,
  !anyDuplicated(b[c("Group","Category")]),all(b$N_genes[b$Category=="Overall"]==114),
  all(abs(b$Observed/b$Expected-b$Estimate)<1e-5))

base <- list(geom_vline(xintercept=1,linetype=2,color="grey60"),theme_classic(10),
  theme(axis.ticks.y=element_blank(),legend.position="top"))

p <- ggplot(a,aes(Estimate,Category))+base+
  geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation="y",width=.12)+geom_point(size=2)+
  geom_text(aes(x=max(CI_high)*1.05,label=sprintf("%.2f (%.2f-%.2f) %s",Estimate,CI_low,CI_high,stars)),
            hjust=0,size=3)+
  scale_x_continuous(expand=expansion(mult=c(.05,.65)))+
  labs(x="Rate ratio (proband/sibling)",y=NULL)
save_panel(p,"Figure4A_RR_forest",16,6)

pd <- position_dodge(width=.55)
p <- ggplot(b,aes(Estimate,Category,color=Group,group=Group))+base+
  geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation="y",width=.12,position=pd)+
  geom_point(size=2,position=pd)+geom_text(aes(x=CI_high+.25,label=stars),position=pd,size=3.3)+
  scale_color_manual(values=c(PRO="#C95131",SIB="#377EB8"),
                     labels=c(PRO="NDD probands",SIB="Unaffected siblings"))+
  scale_x_continuous(expand=expansion(mult=c(.05,.12)))+
  labs(x="Observed-to-expected ratio",y=NULL,color=NULL)
save_panel(p,"Figure4B_OE_forest",15,8)

# 2. GTEx tissue expression
x <- subset(read.csv("data/GTEx_sampling.csv"),GeneSet=="115")
pal <- c(Control="#377EB8",Hotspot="#E69F00",NDD_associated="#D73027")
x$Tissue <- factor(x$Tissue,unique(x$Tissue))
x$Group <- factor(x$Group,names(pal))
stopifnot(nrow(x)>0,!anyNA(x$Group),all(table(x$Tissue,x$Group)==1),all(x$Mean>=0 & x$Mean<=100))

p <- ggplot(x,aes(Tissue,Mean,color=Group,group=Group))+
  geom_ribbon(data=subset(x,Group!="Hotspot"),aes(ymin=Lower,ymax=Upper,fill=Group),alpha=.13,color=NA)+
  geom_line(linewidth=.4)+geom_point(size=.7)+scale_color_manual(values=pal)+scale_fill_manual(values=pal)+
  scale_y_continuous(limits=c(0,100),expand=c(0,0))+
  labs(x=NULL,y="Proportion of expressed genes (%)",color=NULL,fill=NULL)+theme_classic(10)+
  theme(axis.text.x=element_text(size=6,angle=45,hjust=1),legend.position="top",
        plot.margin=margin(6,6,6,16))+guides(fill="none")
save_panel(p,"Figure4C_GTEx",22,15)

####################Figure 4D and Figure S4B####################
# 3. Download and read the normalized expression matrix
options(timeout=max(3600,getOption("timeout")))
for(fn in c("exprMatrix.tsv.gz","meta.tsv")) if(!file.exists(fn))
  download.file(paste0("https://cells.ucsc.edu/cortex-dev/",fn),fn,mode="wb")

read_sparse <- function(path){
  con <- gzfile(path,"rt")
  on.exit(close(con))
  cells <- strsplit(readLines(con,1),"\t",fixed=TRUE)[[1]][-1]
  blocks <- list()
  repeat{
    lines <- readLines(con,1000)
    if(!length(lines)) break
    z <- fread(text=paste0(paste(lines,collapse="\n"),"\n"),sep="\t",header=FALSE,nThread=2)
    m <- as.matrix(z[,-1,with=FALSE])
    stopifnot(ncol(m)==length(cells),all(is.finite(m)),min(m)>=0)
    rownames(m) <- sub(".*\\|","",z[[1]])
    blocks[[length(blocks)+1]] <- Matrix(m,sparse=TRUE)
  }
  x <- do.call(rbind,blocks)
  colnames(x) <- cells
  stopifnot(!anyDuplicated(cells),!anyDuplicated(rownames(x)),all(nzchar(rownames(x))))
  x
}

mat <- read_sparse("exprMatrix.tsv.gz")
meta <- data.frame(fread("meta.tsv"),row.names=1,check.names=FALSE)
stopifnot(setequal(colnames(mat),rownames(meta)))
so <- CreateSeuratObject(mat,project="Cortex",meta.data=meta[colnames(mat),,drop=FALSE])
rm(mat,meta)
invisible(gc())

# 4. Cell quality control and dimensionality reduction
so$pct.RB <- PercentageFeatureSet(so,pattern="^RP[LS]")
hb <- intersect(c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ"),rownames(so))
so$pct.HB <- if(length(hb)) PercentageFeatureSet(so,features=hb) else rep(0,ncol(so))
so <- subset(so,subset=nFeature_RNA>200 & nFeature_RNA<10000 & pct.RB<7.5 & pct.HB<.05)
stopifnot(ncol(so)==4238)

# UCSC expression values are already normalized
so <- SetAssayData(so,assay="RNA",layer="data",new.data=log1p(GetAssayData(so,assay="RNA",layer="counts")))
set.seed(123)
so <- FindVariableFeatures(so,selection.method="dispersion",nfeatures=2000,verbose=FALSE)
so <- ScaleData(so,features=VariableFeatures(so),verbose=FALSE)
so <- RunPCA(so,features=VariableFeatures(so),npcs=30,verbose=FALSE)
so <- FindNeighbors(so,dims=1:8,verbose=FALSE)
so <- FindClusters(so,resolution=.1,algorithm=1,verbose=FALSE)
so <- RunTSNE(so,dims=1:8,seed.use=123,verbose=FALSE)
print(table(so$seurat_clusters))

# 5. Cluster-specific markers and cell-type annotation
mk <- FindAllMarkers(so,only.pos=TRUE,min.pct=.25,logfc.threshold=.1,test.use="wilcox",slot="data",verbose=FALSE)
mk <- mk |> filter(p_val_adj<.05,avg_log2FC>.25) |> arrange(cluster,p_val_adj,desc(avg_log2FC))
write.csv(mk,"output/scRNA_cluster_markers.csv",row.names=FALSE)

panel <- c("SLC17A7","SLC17A6","SATB2","TBR1","NEUROD6","GAD1","GAD2","SLC32A1","LHX6","ERBB4",
  "SOX2","HES1","VIM","PAX6","HOPX","COL1A1","COL3A1","DCN","LUM","FMOD","P2RY12","CX3CR1","C1QA","C1QB","TREM2",
  "PECAM1","VWF","CLDN5","KDR","FLT1","PDGFRB","RGS5","KCNJ8","PDGFRA","CSPG4","SOX10","OLIG1","OLIG2")
save_panel(DotPlot(so,features=intersect(panel,rownames(so)))+RotatedAxis(),"scRNA_lineage_markers",32,10)

types <- c("Excitatory neuron","Radial glia","Inhibitory neuron","Fibroblast",
           "Microglia","Vascular-associated cell","OPC-like cells")
id <- match(as.character(so$seurat_clusters),as.character(0:6))
if(anyNA(id)||any(tabulate(id,7)!=c(1816,1074,1060,105,84,53,46)))
  stop("Review cluster identities before assigning labels.")
so$celltype <- factor(types[id],levels=types)
Idents(so) <- "celltype"

# 6. Hotspot gene sets and overall module scores
g <- read.csv("data/hotspot115_genes.csv",check.names=FALSE)
group <- norm(g[["Support class"]])
genes <- trimws(g$Gene)
alias <- c(TAFA4="FAM19A4",YARS1="YARS",GALNT17="WBSCR17",GFUS="TSTA3",SEPTIN2="SEPT2",CEMIP2="TMEM2")
i <- genes %in% names(alias)
genes[i] <- unname(alias[genes[i]])
stopifnot(length(genes)==115,!anyDuplicated(genes),all(table(factor(group,levels=cl))==c(44,23,48)))

sets <- lapply(cl,function(k) intersect(genes[group==k],rownames(so)))
names(sets) <- c("Both","Denovonear-only","3D-CLUMP-only")
stopifnot(all(lengths(sets)>=5))
write.csv(data.frame(Class=names(sets),Total=c(44,23,48),Detected=lengths(sets)),
          "output/scRNA_gene_detection.csv",row.names=FALSE)

so <- AddModuleScore(so,features=list(intersect(genes,rownames(so))),name="hotspot_module_score",
                     assay="RNA",slot="data",ctrl=100,seed=123)
xy <- Embeddings(so,"tsne")
md <- so[[]][rownames(xy),]
d <- data.frame(Cell=rownames(xy),tSNE_1=xy[,1],tSNE_2=xy[,2],
                hotspot_score=md$hotspot_module_score1,Celltype=md$celltype)

p <- ggplot(d,aes(tSNE_1,tSNE_2,color=hotspot_score))+geom_point(size=1.5,alpha=.8)+
  scale_color_gradient2(low="#3B549D",mid="#F3EED9",high="#B53300",midpoint=median(d$hotspot_score))+
  theme_void()+theme(plot.margin=margin(6,8,6,6))+labs(color="Module score")
save_panel(p,"Figure4D_scRNA_tsne",12,10)
write.csv(d,"output/Figure4D_scRNA_scores.csv",row.names=FALSE)

# 7. Class-specific module scores and cell-type comparisons
so <- AddModuleScore(so,features=unname(sets),name="S4B_Module",assay="RNA",slot="data",ctrl=100,seed=123)
s <- bind_rows(lapply(seq_along(sets),function(i){
  z <- as.numeric(scale(so[[]][[paste0("S4B_Module",i)]]))
  bind_rows(lapply(types,function(ct){
    x <- z[so$celltype==ct]
    y <- z[so$celltype!=ct]
    data.frame(Class=names(sets)[i],Celltype=ct,N_target=length(x),N_other=length(y),
      Mean_Z=mean(x),Median_Z=median(x),SD_Z=sd(x),Mean_Z_other=mean(y),Delta_mean_Z=mean(x)-mean(y),
      P=wilcox.test(x,y,alternative="two.sided",exact=FALSE)$p.value)
  }))
}))

# 8. Benjamini-Hochberg correction across 21 comparisons
s$FDR <- p.adjust(s$P,"BH")
stopifnot(nrow(s)==21,all(s$N_target+s$N_other==4238),all(is.finite(s$FDR)))
write.csv(s,"output/FigureS4B_statistics.csv",row.names=FALSE)

bubble <- s[c("Class","Celltype","Mean_Z","P","FDR")]
ck <- merge(bubble,read.csv("data/scRNA_bubble.csv"),by=c("Class","Celltype"),all=TRUE)
if(nrow(ck)!=21||anyNA(ck)||any(abs(ck$Mean_Z.x-ck$Mean_Z.y)>1e-6)||
   any(abs(ck$P.x-ck$P.y)>1e-6)||any(abs(ck$FDR.x-ck$FDR.y)>1e-6))
  stop("Review differences from the deposited statistics.")
write.csv(bubble,"output/scRNA_bubble.csv",row.names=FALSE)
