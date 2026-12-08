library(BayesDeBulk)

rep.num=1 # number replicate 
n.iter=10000 # number of gibbs sampling
burn.in=1000 # number of burn-in
n=50 # sample size
p=200 #--number of genes
K=10 # number of cell types
Sim=2 
noise=0 # - noise level in synthetic data
perc=.5 # percentage of markers known a priori
var.v=1

set.seed(2)
  
## -- load function
setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"BayesDeBulk Implementation",""))

# -- load data
sim.num<-1
Cells<-k.fix<-K
DIR<-paste0("Synthetic data generation/Synthetic Data/Cell_",K,"_p",p,"_n",n,"_fold_differ_higher_variance/")

library(ggpubr)
load(paste0(DIR,"/noise_",noise,"/Sim_",sim.num,".rda"))
p<-dim(Y)[1]

# -- run gibbs sampling
geneID<-paste0("Gene",1:dim(Y)[1])
rownames(Y)<-geneID
index.matrix[,1]<-paste0("Cell",index.matrix[,1])
index.matrix[,2]<-paste0("Cell",index.matrix[,2])
index.matrix[,3]<-paste0("Gene",index.matrix[,3])

index.matrix.new<-NULL
select<-index
for (s in 1:K) {
  select[[s]]<-paste0("Gene",sample(index[[s]],perc*length(index[[s]])))
  index.matrix.new<-rbind(index.matrix.new,index.matrix[index.matrix[,1]==paste0("Cell",s) & !is.na(match(index.matrix[,3],select[[s]])),])
}

index.sample<-seq((rep.num-1)*n+1,rep.num*n)
Y.rep<-Y[,index.sample]
Y.rep<-t(apply(Y.rep,1,function(x)(x-mean(x))/sd(x)))

out<-BayesDeBulk(n.iter=n.iter,burn.in=burn.in,Y=list(Y.rep),markers=index.matrix.new)

pi.post<-out[[1]] # matrix of cell type fraction


