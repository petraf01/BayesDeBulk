library(ggplot2)
library(ggpubr)

setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"/Code/other_algorithms",""))

n=50; 

# -- load RNA data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_RNA_v12_n_",n,".rda"))

# -- save RNA data in tsv format
for (rep in 1:30){
  write.table(cbind(geneID,data.mix[,seq((rep-1)*n+1,rep*n)]),file=paste0("Code/other_algorithms/data/Multiomic_RNA_rep_",rep,"_n_",n,".tsv"),
              row.names=FALSE,col.names=c("geneID",paste0("sample",seq(1,n))),append=FALSE,quote=FALSE,sep="\t")
}

# -- load Proteome data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_Proteome_v12_n_",n,".rda"))

# -- save Proteome data in tsv format
for (rep in 1:30){
  write.table(cbind(geneID,data.mix[,seq((rep-1)*n+1,rep*n)]),file=paste0("Code/other_algorithms/data/Multiomic_Proteome_rep_",rep,"_n_",n,".tsv"),
              row.names=FALSE,col.names=c("geneID",paste0("sample",seq(1,n))),append=FALSE,quote=FALSE,sep="\t")
}


# -- load LM22 signature
library(BayesDeBulk)
data(LM22)
write.table(LM22,file="Code/other_algorithms/data/LM22.tsv",sep="\t",append=FALSE,quote=FALSE,col.names=colnames(LM22),row.names=rownames(LM22))

# load Cibersort source code
source("Code/other_algorithms/cibersort_function.R")

# Run deconvolution based on RNA data for different replicates
fit.rna<-list(NULL,NULL)
for (rep.num in 1:30){
  mixture_file<-paste0(dirname(rstudioapi::getSourceEditorContext()$path),"/data/Multiomic_RNA_rep_",rep.num,"_n_",n,".tsv")

  fit.rna[[rep.num]]<-CIBERSORT(sig_matrix=paste0(dirname(rstudioapi::getSourceEditorContext()$path),"/data/LM22.tsv"), 
                                mixture_file=mixture_file, 
                                perm=0, QN=FALSE, absolute=FALSE, abs_method='sig.score')
  
print(rep.num)
}  

# Run deconvolution based on proteome data for different replicates
fit.pro<-list(NULL,NULL)
for (rep.num in 1:30){
  mixture_file<-paste0(dirname(rstudioapi::getSourceEditorContext()$path),"/data/Multiomic_Proteome_rep_",rep.num,"_n_",n,".tsv")
  fit.pro[[rep.num]]<-CIBERSORT(sig_matrix=paste0(dirname(rstudioapi::getSourceEditorContext()$path),"/data/LM22.tsv"), 
                                mixture_file=mixture_file, 
                                perm=0, QN=FALSE, absolute=FALSE, abs_method='sig.score')
  print(rep.num)
}  
