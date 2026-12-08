set.seed(1)

library(xCell)
set.seed(1)
setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"/Code/other_algorithms",""))

n=50; 
rep.num=1; # replicate dataset to select

# -- load RNA data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_RNA_v12_n_",n,".rda"))
data<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]

rownames(data)<-geneID

# -- load Proteome data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_Proteome_v12_n_",n,".rda"))
proteome<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
rownames(proteome)<-geneID

# --- run xCell
xcell.r<-xCellAnalysis(data)
xcell.rna[[rep.num]]<-xcell.r
  
xcell.g<-xCellAnalysis(proteome)
xcell.global[[rep.num]]<-xcell.g
  

