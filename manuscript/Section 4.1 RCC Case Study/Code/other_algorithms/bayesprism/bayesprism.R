library(BayesPrism)
library(stringr)

setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"Code",""))

# -- load data
# -- load global data
data<-read.table("Data/protein_MD_filter_BC_imputed.tsv",header=TRUE,sep="\t",row.names=1)
geneID<-rownames(data)
sampleid<-colnames(data)

# -- load rna data
rna<-read.table("Data/tpm_filter_matrix.tsv",header=TRUE,sep="\t",row.names=1)
geneID.rna<-rownames(rna)
sampleid.rna<-colnames(rna)
rna = normalize.quantiles(as.matrix(rna))
rna<-log(rna+1)

# - match global and rna
mg<-match(sampleid,sampleid.rna)
rna<-rna[,mg[!is.na(mg)]]
data<-data[,!is.na(mg)]
sampleid<-sampleid[!is.na(mg)]
rownames(rna)<-geneID.rna
rownames(data)<-geneID

sampleid<-str_replace(str_replace(as.character(sampleid),"[[.]]","-"),"[[.]]","-")

# -- load clinical data
clinical<-read.table("Data/col_annot_meta_20220526.tsv",header=TRUE,sep="\t")

mg<-match(sampleid,clinical[,2])
clinical<-clinical[mg,]

x<-table(clinical[,"tumorClass"])
list<-names(x); list<-list[list!="PUC"]
index<-!is.na(match(clinical[,"tumorClass"],list))
data<-data[,index]
rna<-rna[,index]
clinical<-clinical[index,]
sampleid<-sampleid[index]

# -- load LM22
library(BayesDeBulk)
data(LM22)
mean.expr.ccrcc7<-read.table("Code/other_algorithms/scrna_expression/ccrcc.pseudobulk.logtpm.ave.csv",
                             sep=",",header=TRUE,row.names=1)

gene<-intersect(rownames(mean.expr.ccrcc7),rownames(rna))
rna<-rna[gene,]
mean.expr.ccrcc7<-mean.expr.ccrcc7[gene,]

# -- match signature with mixture
mg<-match(rownames(mean.expr.ccrcc7),rownames(rna))
mean.expr.ccrcc7<-mean.expr.ccrcc7[!is.na(mg),]
rna<-rna[mg[!is.na(mg)],]

object<-new.prism(t(mean.expr.ccrcc7),input.type="GEP" ,mixture=t(rna),
                  cell.type.labels=colnames(mean.expr.ccrcc7),cell.state.labels=NULL,key=NULL)
out<-run.prism(object)



