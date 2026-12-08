# ---  load packages
library(BayesPrism)
library(stringr)

require("biomaRt")
require(GEOquery)
library(DESeq2)
require(Biobase)
library(preprocessCore)
library("illuminaHumanv4.db")
library("EnrichmentBrowser")  

#### -- Download Data
setwd(dirname(rstudioapi::getSourceEditorContext()$path))

gset <- getGEOSuppFiles("GSE107990",makeDirectory=FALSE)
gset2 <- getGEO("GSE107990")

b2<-read.table("GSE107990_non-normalized.txt.gz",header=TRUE,sep="\t")
probeID<-b2[,1]
b2<-b2[,grep("_D0_",colnames(b2))] 
b2<-b2[,grep("AVG_Signal",colnames(b2))] 

gene<-data.frame(Gene=unlist(mget(x = probeID,envir = illuminaHumanv4SYMBOL)))
gene<-cbind(rownames(gene),gene[,1])[!is.na(gene[,1]),]

mg<-match(probeID,gene[,1])  
b2<-b2[!is.na(mg),]
gene<-gene[mg[!is.na(mg)],]

index<-(rowSums(is.na(b2))==0)
b2<-b2[index,]
gene<-gene[index,]
# --- normalize
data<-as.matrix(b2)
data.norm<-normalize.quantiles(as.matrix(data))
data<-data.norm
colnames(data)<-colnames(b2)

# -- remove duplicate genes
geneID<-gene[,2]
gene.dup<-unique(geneID[duplicated(geneID)])
data.new<-data[is.na(match(geneID,gene.dup)),]
geneID.new<-geneID[is.na(match(geneID,gene.dup))]

for (s in 1:length(gene.dup)){
  sel<-data[geneID==gene.dup[s],]
  data.new<-rbind(data.new,apply(sel,2,mean)) # -- take average across probes
}
data<-data.new
geneID.new<-c(geneID.new,gene.dup)
geneID<-geneID.new
rownames(data)<-geneID

#-- load signature
library(BayesDeBulk)
data(LM22)

# -- match signature with mixture
mg<-match(rownames(LM22),rownames(data))
LM22<-LM22[!is.na(mg),]
data<-data[mg[!is.na(mg)],]

# -- Run BayesPrism
object<-new.prism(t(LM22),input.type="GEP" ,mixture=t(data),
                  cell.type.labels=colnames(LM22),cell.state.labels=NULL,key=NULL)
out<-run.prism(object)
