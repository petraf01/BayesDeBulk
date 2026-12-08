
set.seed(1)
library(MCPcounter)  

setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"/Code/other_algorithms",""))

n=50; 

# -- load RNA data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_RNA_v12_n_",n,".rda"))

# -- load Proteome data
load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_Proteome_v12_n_",n,".rda"))

for (rep.num in 1:30){
  # -- load RNA data
  data<-data.mix.rna[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
  
  # -- load RNA data
  proteome<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]

  ExampleEstimates=MCPcounter.estimate(data,featuresType="HUGO_symbols")
  mcpcounter.rna[[rep.num]]<-ExampleEstimates
  
  ExampleEstimates=MCPcounter.estimate(proteome,featuresType="HUGO_symbols")
  mcpcounter.global[[rep.num]]<-ExampleEstimates
  
}

