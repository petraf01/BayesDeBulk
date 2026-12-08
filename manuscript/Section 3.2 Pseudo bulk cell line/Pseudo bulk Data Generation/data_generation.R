
library(ComplexHeatmap)
library(stringr)
library("rstudioapi")

setwd(dirname(rstudioapi::getSourceEditorContext()$path))

# -- load signatures from Rieckmann et al
load("real data/Rieckmann/matr_ss.RData")
name<-colnames(matr_ss)
name<-str_replace(str_replace(str_replace(str_replace(str_replace(str_replace(name,"LFQ.intensity.imputed_",""),"_steady.state",""),"_01",""),"_02",""),"_03",""),"_04","")
type<-unique(name)

# -- combine some signatures
matr_new<-(matr_ss[,name==type[1]]+matr_ss[,name==type[2]]+matr_ss[,name==type[3]])/3 # B cells

matr_new<-cbind(matr_new,(matr_ss[,name=="T4.naive"]+matr_ss[,name=="T4.CM"]+matr_ss[,name=="T4.EM"]+matr_ss[,name=="T4.EMRA"])/4)
matr_new<-cbind(matr_new,(matr_ss[,name=="T8.naive"]+matr_ss[,name=="T8.CM"]+matr_ss[,name=="T8.EM"]+matr_ss[,name=="T8.EMRA"])/4)
matr_new<-cbind(matr_new,(matr_ss[,name=="mDC" ]+matr_ss[,name=="pDC"])/2)
matr_new<-cbind(matr_new,(matr_ss[,name=="NK.bright" ]+matr_ss[,name=="NK.dim"])/2)
matr_new<-cbind(matr_new,(matr_ss[,name=="MO.classical" ]+matr_ss[,name=="MO.intermediate"]+matr_ss[,name=="MO.nonclassical"])/3)
matr_new<-cbind(matr_new,(matr_ss[,name=="Eosinophil"]))
matr_new<-cbind(matr_new,(matr_ss[,name=="Neutrophil"]))

cell<-rep(c("B cells","T4","T8","DC","NK","MO",	"Eosinophil",	"Neutrophil"),each=4)

matr_new<-t(apply(matr_new,1,function(x) (x-mean(x))/sd(x)))

# - mix data
type<-unique(cell)
name<-cell
matr_ss<-matr_new

library(gtools)
type<-type[c(1,2,3,5,6,8)]

set.seed(1)
n=50
pi<-rdirichlet(n,rep(.5,length(type))) # --- simulate weights

# -- generate proteome data
n.rep<-30 # number of replicates

mu<-NULL
for (k in 1:length(type)) mu<-cbind(mu,apply(matr_ss[,name==type[k]],1,mean))
sd.mean<-sd(c(mu))/2

data.mix<-NULL
for (k.rep in 1:n.rep){
  
  x<-(pi%*%t(mu+matrix(rnorm(length(mu),0,sd.mean),dim(mu)[1],dim(mu)[2])))
  sd.error=(sd(x)-.5*sd(x))/0.5
  
  error<-matrix(rnorm(dim(mu)[1]*n,0,sd.error),n,dim(mu)[1])
  
  data.s<-x+error 
  data.mix<-cbind(data.mix,t(data.s))
}

colnames(pi)<-type
geneID<-rownames(matr_ss)
rownames(data.mix)<-geneID
save(geneID,data.mix,pi,file=paste0("pseudo bulk data/Multiomic_Proteome_v12_n_",n,".rda"))

# -- generate RNA data
# -- load data
require("biomaRt")
require(GEOquery)
library(DESeq2)
require(Biobase)
gset <- getGEO("GSE60424", destdir=".", AnnotGPL=T)

library("org.Hs.eg.db") # remember to install it if you don't have it already

library(GEOquery)
sfiles = getGEOSuppFiles('GSE60424')
fnames = rownames(sfiles)
b2 = read.delim(fnames[1],header=TRUE)

library("org.Hs.eg.db")
symbols <- mapIds(org.Hs.eg.db, keys = as.character(b2[,1]), keytype = "ENSEMBL", column="SYMBOL")

b2<-apply(b2[!is.na(symbols),-1],2,as.numeric)
symbols<-symbols[!is.na(symbols)]

index<-(rowSums(b2==0)<.9*dim(b2)[2]) # -- delete genes with more than 90% zeros
b2<-b2[index,]
symbols<-symbols[index]

# -- delete replicate
data<-b2
gene.dup<-unique(symbols[duplicated(symbols)])
data.new<-data[is.na(match(symbols,gene.dup)),]
geneID<-symbols[is.na(match(symbols,gene.dup))]

for (s in 1:length(gene.dup)){
  sel<-data[symbols==gene.dup[s],]
  data.new<-rbind(data.new,sel[apply(sel[,-c(1,2)],1,var)==max(apply(sel[,-c(1,2)],1,var)),])
}
data<-data.new
geneID<-c(geneID,gene.dup)

library("preprocessCore")
sample<-colnames(data)
colnames(data)<-sample

# -- generating the mixture
clinical<-read.table("real data/GSE60424/GSE60424_series_matrix.txt",header=TRUE,fill=TRUE,row.names=NULL, stringsAsFactors = FALSE)
clinical<-clinical[,-1]
mg<-match(colnames(data),colnames(clinical))

cell.sample<-clinical[11,mg]
cell.sample<-str_replace((cell.sample),"celltype: ","")

index<-(cell.sample!="Whole Blood")
cell.sample<-cell.sample[index]
data<-data[,index]


# -- generate mixture
library(gtools)
set.seed(1)

# -- derive mean of each cell type
cell.type.rna<-c("B-cells","CD4","CD8","NK","Monocytes","Neutrophils")
mu<-NULL
for (k in 1:length(type)) {
  index.s<-seq(1,length(cell.sample))[cell.sample==cell.type.rna[k]]
  mu<-cbind(mu,log(apply(data[,index.s],1,mean)+1,2))  # -- log2 transform count data
}

sd.mean<-sd(c(mu))/2
data.mix<-NULL
for (k.rep in 1:n.rep){
  x<-(pi%*%t(mu+matrix(rnorm(length(mu),0,sd.mean),dim(mu)[1],dim(mu)[2])))
  sd.error=(sd(x)-.5*sd(x))/0.5
  
  error<-matrix(rnorm(dim(data)[1]*n,0,sd.error),n,dim(data)[1])
  
  data.s<-x+error 
  data.mix<-cbind(data.mix,t(data.s))
}

rownames(data.mix)<-geneID
save(geneID,data.mix,pi,file=paste0("pseudo bulk data/Multiomic_RNA_v12_n_",n,".rda"))






