rm(list = ls())

# PBMC data

library(BayesPrism)
library(stringr)

n=50
# -- load RNA data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_RNA_v12_n_",n,".rda"))
data<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]

rownames(data)<-geneID

# -- load Proteome data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_Proteome_v12_n_",n,".rda"))
proteome<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
rownames(proteome)<-geneID

rep.num<-1

print(rep.num)
# -- load RNA data
data<-data.mix.rna[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
  
# -- load RNA data
proteome<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
  
# -- load LM22
library(BayesDeBulk)
data(LM22)

object<-new.prism(t(LM22),input.type="GEP" ,mixture=(t(proteome))+abs(min(proteome)),
                  cell.type.labels=colnames(LM22),cell.state.labels=NULL,key=NULL)

bayesprism.save<-run.prism(object)

