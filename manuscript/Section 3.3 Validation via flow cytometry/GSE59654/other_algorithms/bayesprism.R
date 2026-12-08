# PBMC data
# --- 
library(BayesPrism)
library(stringr)

#### -- Download Data
setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"/other_algorithms",""))

gset <- getGEOSuppFiles("GSE59654",makeDirectory=FALSE)

b2<-read.table("GSE59654_PBMC.raw.corrected.txt.gz",header=TRUE,sep="\t")
b2<-b2[,-grep("Detection.Pval",colnames(b2))] 

probeID<-b2[,1]
gene<-data.frame(Gene=unlist(mget(x = probeID,envir = illuminaHumanv4SYMBOL)))
gene<-cbind(rownames(gene),gene[,1])[!is.na(gene[,1]),]

mg<-match(b2[,1],gene[,1])  
b2<-b2[!is.na(mg),]
gene<-gene[mg[!is.na(mg)],]

b2<-b2[,-1]

# --- normalize quantiles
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

## Load signature matrix
library(BayesDeBulk)
data(LM22)
cell.type<-colnames(LM22)

mg<-match(rownames(LM22),rownames(data))
LM22<-LM22[!is.na(mg),]
data<-data[mg[!is.na(mg)],]

## Run bayesprism
object<-new.prism(t(LM22),input.type="GEP" ,mixture=t(data),
                  cell.type.labels=colnames(LM22),cell.state.labels=NULL,key=NULL)

out<-run.prism(object)

