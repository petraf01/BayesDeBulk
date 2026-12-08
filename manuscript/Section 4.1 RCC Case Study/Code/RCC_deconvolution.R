# -- load function
library(preprocessCore)
library(BayesDeBulk)
library(stringr)

setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"Code",""))

# --
EXTRA<-"YES" # Add extra component characterizing tumor cells without including a signature, takes values "YES" and "NO"

# -- load protein data
data<-read.table("Data/protein_MD_filter_BC_imputed.tsv",header=TRUE,sep="\t",row.names=1)
geneID<-rownames(data)
sampleid<-colnames(data)

# -- load rna data
rna<-read.table("Data/tpm_filter_matrix.tsv",header=TRUE,sep="\t",row.names=1)
geneID.rna<-rownames(rna)
sampleid.rna<-colnames(rna)
rna = normalize.quantiles(as.matrix(rna))
rna<-log(rna+1)

# - match protein and rna data
mg<-match(sampleid,sampleid.rna)
rna<-rna[,mg[!is.na(mg)]]
data<-data[,!is.na(mg)]
sampleid<-sampleid[!is.na(mg)]
rownames(rna)<-geneID.rna
rownames(data)<-geneID
colnames(data)<-colnames(rna)<-sampleid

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

data<-t(apply(data,1,function(x)(x-mean(x))/sd(x)))
rna<-t(apply(rna,1,function(x)(x-mean(x))/sd(x)))

# -- load LM22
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


if (EXTRA=="YES") {
  marker.list[[s+3]]<-character(0)
  cell.type<-names(marker.list)<-c(cell.type,"Macrophages A","Macrophages B","Tumor")
} else {
  cell.type<-names(marker.list)<-c(cell.type,"Macrophages A","Macrophages B")
}


# --- build index matrix
cell.type<-c(colnames(LM22),cell.type)
index.estimate<-function(cell.type,marker.list,LM22){
index.matrix<-c(NULL,NULL,NULL)
for (s in 1:length(cell.type)){
  for (k in 1:length(cell.type)) {
    if (s!=k){
      
    if (s<=dim(LM22)[2] & k<=dim(LM22)[2]){
    index<-(LM22[,s]>1000 & LM22[,s]>5*LM22[,k])
    gene.1<-rownames(LM22)[index]
    if (length(gene.1)>0) index.s<-cbind(rep(cell.type[s],length(gene.1)),rep(cell.type[k],length(gene.1)),gene.1)
    index.matrix<-rbind(index.matrix,index.s)
    }
    
    if (s<=dim(LM22)[2] & k>dim(LM22)[2]){
      index<-(LM22[,s]>1000)
      gene.1<-rownames(LM22)[index]
      gene.1<-gene.1[is.na(match(gene.1,marker.list[[k-dim(LM22)[2]]]))]
      if (length(gene.1)>0) index.s<-cbind(rep(cell.type[s],length(gene.1)),rep(cell.type[k],length(gene.1)),gene.1)
      index.matrix<-rbind(index.matrix,index.s)
      
    }
      
      if (k<=dim(LM22)[2] & s>dim(LM22)[2]){
        gene.1<-marker.list[[s-dim(LM22)[2]]]
        gene.1<-gene.1[is.na(match(gene.1,rownames(LM22)[(LM22[,k]>1000)]))]
        if (length(gene.1)>0) index.s<-cbind(rep(cell.type[s],length(gene.1)),rep(cell.type[k],length(gene.1)),gene.1)
        index.matrix<-rbind(index.matrix,index.s)
        
      }
    
      if (s>dim(LM22)[2] & k>dim(LM22)[2]){
        gene.1<-marker.list[[s-dim(LM22)[2]]]
        gene.2<-marker.list[[k-dim(LM22)[2]]]
        gene.1<-gene.1[is.na(match(gene.1,gene.2))]
        if (length(gene.1)>0) index.s<-cbind(rep(cell.type[s],length(gene.1)),rep(cell.type[k],length(gene.1)),gene.1)
        if (length(gene.1)==0) print(length(gene.1))
        index.matrix<-rbind(index.matrix,index.s)
      }
    }
    
  }
}
index.matrix<-index.matrix[!is.na(index.matrix[,3]),]
return(index.matrix)
}

index.matrix<-index.estimate(cell.type,marker.list,LM22)

# -- Run algorithm
n.iter<-10000
burn.in<-1000
k.fix<-length(cell.type)
data<-t(apply(data,1,function(x)(x-mean(x[!is.na(x)]))/sd(x[!is.na(x)])))
rna<-t(apply(rna,1,function(x)(x-mean(x[!is.na(x)]))/sd(x[!is.na(x)])))

out<-BayesDeBulk(n.iter=n.iter,burn.in=burn.in,Y=list(data,rna),markers=index.matrix)

mean.post<-out[[1]]

# -- Adjust cell type fractions by tumor purity derived via TSNet
load(file="TSNet_purity/Estimated_purity_cancer_RNA.rda")
mg<-match(colnames(data),sampleid)

purity<-purity[[1]][mg]

for (s in 1:dim(mean.post)[1]) mean.post[s,]<-mean.post[s,]*(1-purity[s])

