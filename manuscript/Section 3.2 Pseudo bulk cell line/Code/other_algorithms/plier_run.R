library(PLIER)
set.seed(1)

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

# -- load signature
library(BayesDeBulk)
data(LM22)
cell.type<-colnames(LM22)

binary<-matrix(0,dim(LM22)[1],dim(LM22)[2])
for (s in 1:dim(binary)[2]) binary[LM22[,s]>=1000,s]<-1
rownames(binary)<-rownames(LM22)
colnames(binary)<-colnames(LM22)

plier.summary<-function(fit){
  cell<-sub(".*,", "", rownames(fit$B))

  cell.est<-unique(cell)
  select<-NULL
  for (s in 1:length(cell.est)){
  if (sum(cell==cell.est[s])==1) select<-cbind(select,fit$B[cell==cell.est[s],]) else select<-cbind(select,apply(fit$B[cell==cell.est[s],],2,sum))
}
colnames(select)<-cell.est
return(select)
}

fit.pro<-fit.rna<-list(NULL,NULL)
for (rep.num in 1:30){
  # -- load RNA data
  data<-data.mix.rna[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
  
  # -- load RNA data
  proteome<-data.mix[,seq((rep.num-1)*n+1,(rep.num-1)*n+n)]
  
data<-t(apply(data,1,function(x)((x-mean(x))/sd(x))))
fit<-PLIER(as.matrix(data),priorMat = as.matrix(binary),k=22,frac=1,scale=TRUE)
fit.rna[[rep.num]]<-plier.summary(fit)

proteome<-t(apply(proteome,1,function(x)((x-mean(x))/sd(x))))
fit<-PLIER(as.matrix(proteome),priorMat = as.matrix(binary),k=22,frac=1,scale=TRUE)
fit.pro[[rep.num]]<-plier.summary(fit)

}
plier.global<-fit.pro
plier.rna<-fit.rna

