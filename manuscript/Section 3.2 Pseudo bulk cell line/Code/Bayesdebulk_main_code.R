library(stringr)
library(preprocessCore)
library(BayesDeBulk)

set.seed(1)
setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"/Code",""))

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

# -- load LM22 and build matrix "markers"
data(LM22)
cell.type<-colnames(LM22)

index.matrix<-NULL
for (s in 1:dim(LM22)[2]){
  for (k in 1:dim(LM22)[2]){
    
    if (k!=s){
      i<-(LM22[,s]>1000 & (LM22[,s]>5*LM22[,k]) )   #(LM22[,s]>5*LM22[,k] & LM22[,s]>2000)
      marker.unique<-rownames(LM22)[i]
      
      if (length(marker.unique)>=1){
        index.matrix<-rbind(index.matrix,cbind(rep(colnames(LM22)[s],each=length(marker.unique)),
                                               rep(colnames(LM22)[k],each=length(marker.unique)),
                                               marker.unique))
      }
    }
  }
}

# --- run BayesDeBulk
n.iter<-10000
burn.in<-1000

cell.type<-colnames(LM22)
data<-t(apply(data,1,function(x)(x-mean(x))/sd(x)))
proteome<-t(apply(proteome,1,function(x)(x-mean(x))/sd(x)))

# -- run multiomic-based deconvolution
gibbs<-BayesDeBulk(n.iter=n.iter,burn.in=burn.in,Y=list(data,proteome),markers=index.matrix)

mean.post<-gibbs[[1]] # -- matrix (sample x cell types) of cell type fraction based on multiomic-based deconvolution

# -- run RNA-based deconvolution
LM22<-t(apply(LM22,1,function(x)(x-mean(x))/sd(x)))
gibbs<-BayesDeBulk(n.iter=n.iter,burn.in=burn.in,Y=list(data),markers=index.matrix,prior=LM22)

mean.post.RNA<-gibbs[[1]] # -- matrix (sample x cell types) of cell type fraction based on RNA-based deconvolution

# -- run proteome-based deconvolution
gibbs<-BayesDeBulk(n.iter=n.iter,burn.in=burn.in,Y=list(proteome),markers=index.matrix,prior=LM22)

mean.post.PRO<-gibbs[[1]] # -- matrix (sample x cell types) of cell type fraction based on proteome-based deconvolution
