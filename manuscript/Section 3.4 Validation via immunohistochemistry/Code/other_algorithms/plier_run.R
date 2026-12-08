set.seed(1)

 # -- load global
load(file="Data/Data.rda")

geneID<-proteome[,2]
global<-proteome[,-seq(1,9)]
rownames(global)<-geneID

rna<-RNA

# -- load scRNA signature
sc.immune<-read.table("Signature_matrix/SC_GeneList.csv",sep=",",fill=TRUE,header=TRUE,stringsAsFactors =FALSE)

# -- load LM22
library(BayesDeBulk)
data(LM22)
LM22<-cbind(LM22[,-seq(17,18)],rowSums(LM22[,seq(17,18)])/2) # dendritic
LM22<-cbind(LM22[,-seq(11,12)],rowSums(LM22[,seq(11,12)])/2) # nk cells
LM22<-cbind(LM22[,-seq(15,16)],rowSums(LM22[,seq(15,16)])/2) # mast cell
LM22<-cbind(LM22[,-seq(1,2)],rowSums(LM22[,seq(1,2)])/2) # b cell

colnames(LM22)<-c(colnames(LM22)[c(seq(1,14))],"Dendritic","NK Cells","Mast Cells","B Cells")
cell.type<-c(colnames(LM22),colnames(sc.immune))
lm22<-dim(LM22)[2]

# -- list of genes
list.marker<-list(NULL,NULL)
for (s in 1:dim(LM22)[2]) list.marker[[s]]<-rownames(LM22)[(LM22[,s]>1000)]
for (k in 1:dim(sc.immune)[2]) list.marker[[s+k]]<-sc.immune[sc.immune[,k]!="",k]
cell.type<-c(colnames(LM22),colnames(sc.immune))

# -- create binary matrix
binary<-matrix(0,dim(global)[1],length(cell.type))
for (k in 1:length(cell.type)) { binary[!is.na(match(rownames(global),list.marker[[k]])),k]<-1 }

library(PLIER)

colnames(binary)<-cell.type
rownames(binary)<-rownames(global)

fit<-PLIER(as.matrix(global),priorMat = binary,k=length(cell.type),scale=TRUE,maxPath =1,frac =1)



