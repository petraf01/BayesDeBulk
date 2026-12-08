  set.seed(1)

  library(EPIC)  
  setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"/Code/other_algorithms",""))
  
  n=50; 
  
  # -- load RNA data
  load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_RNA_v12_n_",n,".rda"))
  data<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
  
  rownames(data)<-geneID
  
  # -- load Proteome data
  load(paste0("Pseudo bulk Data Generation/pseudo bulk data/Multiomic_Proteome_v12_n_",n,".rda"))
  proteome<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
  rownames(proteome)<-geneID
  
  for (rep.num in 1:30){
    print(rep.num)
  # -- load RNA data
  data<-data.mix.rna[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]

  # -- load RNA data
  proteome<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]

  # -- load LM22
  library(BayesDeBulk)
  data(LM22)

  epic.r<-EPIC(bulk=data,reference=list(refProfiles=LM22,sigGenes=rownames(LM22)))
  epic.rna[[rep.num]]<-epic.r[["cellFractions"]]

  epic.g<-EPIC(bulk=proteome,reference=list(refProfiles=LM22,sigGenes=rownames(LM22)))
  epic.global[[rep.num]]<-epic.g[["cellFractions"]]
  
  }
  
  boxplot(epic.g[["cellFractions"]])
  boxplot(epic.r[["cellFractions"]])
  
  