library(stringr)
setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"Code/other_algorithms",""))

# -- load proteome and RNA data
load(file="Data/Data.rda")

geneID<-proteome[,2]
global<-proteome[,-seq(1,9)]
rownames(global)<-geneID

rna<-RNA

# -- load LM22
library(BayesDeBulk)
data(LM22)

# -- run epic
library(EPIC)
epic<-EPIC(bulk=global,reference=list(refProfiles=LM22,sigGenes=rownames(LM22)))
epic.pro<-epic$cellFractions

epic<-EPIC(bulk=rna,reference=list(refProfiles=LM22,sigGenes=rownames(LM22)))
epic.rna<-epic$cellFractions
