# PBMC data used in cibersort paper
# -- load function
library(preprocessCore)
library(stringr)

setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"Code/other_algorithms/cibersort",""))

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

write.table(rna,file="Code/other_algorithms/cibersort/rna_cibersort_deconvolution.tsv",sep="\t",
            append=FALSE,quote=FALSE,row.names=rownames(rna),col.names=sampleid)

# -- save scrna signature
scrna<-read.table("Code/other_algorithms/scrna_expression/ccrcc.pseudobulk.logtpm.ave.csv",
                             sep=",",header=TRUE,row.names=1)

gene<-intersect(rownames(scrna),rownames(rna))
write.table(scrna[gene,],file="Code/other_algorithms/scrna_expression/ccrcc.pseudobulk.logtpm.ave.tsv",sep="\t",
            append=FALSE,quote=FALSE,row.names=gene,col.names=colnames(scrna))

source("Code/other_algorithms/cibersort/cibersort_function.R")

cibersort<-CIBERSORT(sig_matrix="Code/other_algorithms/scrna_expression/ccrcc.pseudobulk.logtpm.ave.tsv", 
                         mixture_file="Code/other_algorithms/cibersort/rna_cibersort_deconvolution.tsv", 
                         perm=100, QN=FALSE, absolute=FALSE)

