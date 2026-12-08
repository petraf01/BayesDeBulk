
library(PLIER)

library(preprocessCore)
library(stringr)

setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"Code/other_algorithms/plier",""))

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

data<-t(apply(data,1,function(x)(x-mean(x))/sd(x)))
rna<-t(apply(rna,1,function(x)(x-mean(x))/sd(x)))

# -- load LM22
library(BayesDeBulk)
data(LM22)

LM22<-cbind(LM22[,-seq(5,7)],rowSums(LM22[,seq(5,7)])/3) # cd4
LM22<-cbind(LM22[,-seq(14,15)],rowSums(LM22[,seq(14,15)])/2) # dendritic
LM22<-cbind(LM22[,-seq(8,9)],rowSums(LM22[,seq(8,9)])/2) # nk cells
LM22<-cbind(LM22[,-seq(12,13)],rowSums(LM22[,seq(12,13)])/2) # mast cell
LM22<-cbind(LM22[,-seq(1,2)],rowSums(LM22[,seq(1,2)])/2) # b cell
LM22<-LM22[,-seq(7,9)]
colnames(LM22)<-c(colnames(LM22)[seq(1,8)],"CD4","DC","NK","Mast Cells","B Cells")
LM22<-LM22[,-3]

# -- load signature matrix
signature<-read.table("Signatures/ccrcc.mks.csv",sep=",",fill=TRUE,header=TRUE,row.names=1)
signature<-signature[signature[,"cluster"]!="Macro" & signature[,"cluster"]!="Tumor"&signature[,"cluster"]!="NK" & signature[,"cluster",]!="Tcell"&signature[,"cluster",]!="Tcell_CD8"&signature[,"cluster",]!="Bcell"&signature[,"cluster",]!="Plasma"&signature[,"cluster",]!="Mast",]
cell.type<-(unique(signature[,"cluster"]))
signature<-signature[signature[,"p_val_adj"]<.1 & signature[,"avg_log2FC"]>1,]
marker.list<-list()
for (s in 1:length(cell.type)){
  signature.cell<-signature[signature[,"cluster"]==cell.type[s],]
  marker.list[[s]]<-signature.cell[,"gene"]
}

common<-c("C1QA", "C1QB", "C1QC", "MS4A6A","LYZ","TYROBP","FCGR2A","FCER1G","AIF1","CD14","CD68")
marker.list[[s+1]]<-c(common,"CXCL8", "CXCL2", "CCL4", "CCL3", "CCL4L2", "CXCL3", "CCL3L3", "CCL20", "NFKB1", "IL1B")
marker.list[[s+2]]<-c(common,"CTSL", "LGMN", "ASAH1", "LIPA", "CTSD", "LAMP1")

cell.type<-names(marker.list)<-c(cell.type,"Macrophages A","Macrophages B")

# --- build signature
lm22<-dim(LM22)[2]
cell.type<-c(colnames(LM22),cell.type)
gene.list<-list(NULL,NULL,NULL,NULL)
for (s in 1:length(cell.type)){
  if (s <= lm22) gene.list[[s]]<-rownames(LM22)[LM22[,s]>1000]
  if (s > lm22) gene.list[[s]]<-marker.list[[s-lm22]]
}

names(gene.list)<-cell.type

final<-NULL
for (s in 1:length(gene.list)) final<-rbind(final,cbind(gene.list[[s]],rep(names(gene.list)[s],length(gene.list[[s]]))))

mg<-match(final[,1],rownames(data))
final<-final[!is.na(mg),]

# - create binary
cell<-unique(final[,2])

m1<-match(final[,1],rownames(data))
m2<-match(final[,2],cell)

binary<-matrix(0,dim(data)[1],length(cell))
binary[(m2-1)*dim(data)[1]+m1]<-1
colnames(binary)<-cell
rownames(binary)<-rownames(data)

set.seed(1)
fit<-PLIER(as.matrix(data),priorMat = as.matrix(binary),k=dim(binary)[2],frac=1,scale=TRUE)
heatmap(fit$U)

