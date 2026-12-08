library(psych)
library("preprocessCore")
library(BayesDeBulk)
library(stringr)

## -- A) Run deconvolution analysis

# -- load function
setwd(str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"Code",""))

# -- load data

load(file="Data/Data.rda")

geneID<-proteome[,2]
proteome<-proteome[,-seq(1,9)]
sample<-colnames(proteome)
proteome<-apply(proteome,2,as.numeric)
rownames(proteome)<-geneID

sample.rna<-colnames(RNA)

# -- map IDs
mg<-match(str_replace(str_replace(str_replace(str_replace(str_replace(sample,"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),str_replace(str_replace(str_replace(str_replace(str_replace(clinical[,1],"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"))
clinical<-clinical[mg,]
colnames(proteome)<-clinical[,1]

mg<-match(sample.rna,clinical[,"RNA.ID"])
sample.rna<-clinical[mg,1]
colnames(RNA)<-sample.rna

# -- load scRNA signature
sc.immune<-read.table("Signature_matrix/SC_GeneList.csv",sep=",",fill=TRUE,header=TRUE,stringsAsFactors =FALSE)

# -- load LM22
data(LM22)
LM22<-cbind(LM22[,-seq(17,18)],rowSums(LM22[,seq(17,18)])/2) # dendritic
LM22<-cbind(LM22[,-seq(11,12)],rowSums(LM22[,seq(11,12)])/2) # nk cells
LM22<-cbind(LM22[,-seq(15,16)],rowSums(LM22[,seq(15,16)])/2) # mast cell
LM22<-cbind(LM22[,-seq(1,2)],rowSums(LM22[,seq(1,2)])/2) # b cell

colnames(LM22)<-c(colnames(LM22)[c(seq(1,14))],"Dendritic","NK Cells","Mast Cells","B Cells")
cell.type<-c(colnames(LM22),colnames(sc.immune))
lm22<-dim(LM22)[2]

gene.single<-c(as.matrix(sc.immune)); gene.single<-gene.single[gene.single!=""]
mg<-match(rownames(proteome),unique(c(rownames(LM22),gene.single)))
proteome<-proteome[!is.na(mg),]

mg<-match(rownames(RNA),unique(c(rownames(LM22),gene.single)))
RNA<-RNA[!is.na(mg),]

# --- build index matrix
build.matrix<-function(LM22,cell.type,lm22){


index.matrix<-c(NULL,NULL,NULL)
for (s in 1:length(cell.type)){
  for (k in 1:length(cell.type)) {
    
    if (k!=s){
      if (s <= lm22 & k <= lm22){
        i<-sort(LM22[,s],decreasing=TRUE,index=TRUE)
        
        gene<-NULL
        sss<-0
        for (ss in 1:dim(LM22)[1]){
          compare<-LM22[i$ix[ss],c(s,k)] 
          if (compare[1]>5*compare[2]) {
            gene<-c(gene,rownames(LM22)[i$ix[ss]])
            sss<-sss+1
            if (sss==10) break;
            if (ss==dim(LM22)[1]) print("yes")
          }
        }
        gene.s<-gene
        index.s<-cbind(rep(cell.type[s],length(gene.s)),rep(cell.type[k],length(gene.s)),gene.s)
        
      }
      
      if (s <= lm22 & k > lm22){
        
        i<-sort(LM22[,s],decreasing=TRUE,index=TRUE)
        gene<-rownames(LM22)[i$ix[seq(1,30)]]
        gene<-gene[is.na(match(gene,sc.immune[,k-lm22]))]
        gene<-gene[seq(1,10)]
        index.s<-cbind(rep(cell.type[s],length(gene)),rep(cell.type[k],length(gene)),gene)
        
      }
      
      if (k <= lm22 & s > lm22){
        gene<-sc.immune[,s-lm22]
        index.s<-cbind(rep(cell.type[s],length(gene)),rep(cell.type[k],length(gene)),gene)
      }
      
      if (k > lm22 & s > lm22){
        gene<-sc.immune[,s-lm22]
        gene<-gene[is.na(match(gene,sc.immune[,k-lm22]))]
        if (length(gene)>0) index.s<-cbind(rep(cell.type[s],length(gene)),rep(cell.type[k],length(gene)),gene)
      }
      index.matrix<-rbind(index.matrix,index.s)
    }
  }
}
index.matrix<-index.matrix[index.matrix[,3]!="",]
return(index.matrix)
}

index.matrix<-build.matrix(LM22,cell.type,lm22)

# -- Run BayesDeBulk

n.iter<-20
burn.in<-10
k.fix<-length(cell.type)
proteome<-t(apply(proteome,1,function(x)(x-mean(x[!is.na(x)]))/sd(x[!is.na(x)])))
RNA<-t(apply(RNA,1,function(x)(x-mean(x[!is.na(x)]))/sd(x[!is.na(x)])))

out<-BayesDeBulk(n.iter=n.iter,burn.in=burn.in,Y=list(proteome,RNA),markers=index.matrix)
pi.post<-out[[1]] # - estimated fractions

# -- B) Validation via immunohistochemistry

# -- combine Macrophages into one cell type
  pi.post<-cbind(pi.post,rowSums(pi.post[,c("Macrophages.M0"   , "Macrophages.M1", "Macrophages.M2"   )]))
  colnames(pi.post)[dim(pi.post)[2]]<-"Macrophages"

# -- load clinical data
library(stringr)
mg<-match(str_replace(str_replace(str_replace(str_replace(str_replace(rownames(pi.post),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),str_replace(str_replace(str_replace(str_replace(str_replace(clinical[,1],"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"))
clinical<-clinical[mg,]

# -- load IHC
load(file="IHC/IHC_data.rda")

sampleid<-sapply(strsplit(str_replace(clinical[,"Sample.ID"],"[[.]]","-"), "[-]"), `[`, 1)
sampleid[is.na(sampleid)]<-clinical[is.na(sampleid),"Sample.ID"]

mg<-match(IHC[,1],sampleid)
IHC<-IHC[!is.na(mg),]

clinical<-clinical[mg[!is.na(mg)],]
pi.post<-pi.post[mg[!is.na(mg)],]

# -- Correlate IHC data and deconvolution analysis
immune.cell<-c(pi.post[,"T.cells.CD8"],pi.post[,"Macrophages"])
cell.type<-c("CD8 T cells","Macrophages")

X <- corr.test(pi.post[,c("T.cells.CD8","Macrophages")],
               IHC[, c("X..CD8","X..CD4","X..CCR5")], method="spearman", adjust="none")

