rm(list=ls())
setwd(Sys.getenv("NDD_ROOT","."))

library(RIdeogram)

#Figure 3D
markers <- read.csv("data/Figure3D_markers.csv",stringsAsFactors=FALSE)

data(human_karyotype,package="RIdeogram")
data(gene_density,package="RIdeogram")

dir.create("output",showWarnings=FALSE)

ideogram(
  karyotype=human_karyotype,
  overlaid=gene_density,
  label=markers,
  label_type="marker",
  width=170,
  Lx=220,
  Ly=35,
  output="output/Figure3D.svg"
)

svg2pdf("output/Figure3D.svg",file="output/Figure3D")
