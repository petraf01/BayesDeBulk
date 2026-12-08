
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
  
  ##### -- RUN BayesDeBulk

  library(BayesDeBulk)
  data(LM22)
  
  # -- load data
  sample<-colnames(data)
  data<-apply(data,2,as.numeric)
  library("preprocessCore")
  rownames(data)<-geneID
  
  index<-apply(data,1,sd)
  geneID<-geneID[index!=0]
  data<-data[index!=0,]
  
  cell.type<-colnames(LM22)
  mg<-match(rownames(data),rownames(LM22))
  data<-data[!is.na(mg),]
  LM22<-LM22[mg[!is.na(mg)],]
  geneID<-rownames(data)
  
  # -- index matrix
  index.matrix<-NULL
  for (s in 1:dim(LM22)[2]){
    for (k in 1:dim(LM22)[2]){
      
      if (k!=s){
        i<-(LM22[,s]>1000 & (LM22[,s]>5*LM22[,k]) )   #(LM22[,s]>5*LM22[,k] & LM22[,s]>2000)
        marker.unique<-rownames(LM22)[i]
        
        if (length(marker.unique)>=1){
          index.matrix<-rbind(index.matrix,cbind(rep(cell.type[s],each=length(marker.unique)),
                                                 rep(cell.type[k],each=length(marker.unique)),
                                                 marker.unique))
        }
      }
    }
  }
  
  
  n.iter<-10000
  burn.in<-1000
  k.fix<-length(cell.type)
  
  data<-log(data+1,2)
  data<-t(apply(data,1,function(x)(x-mean(x))/sd(x)))
  LM22<-t(apply(LM22,1,function(x)(x-mean(x))/sd(x)))
  out<-BayesDeBulk(n.iter=n.iter,burn.in=burn.in,Y=list(data),markers=index.matrix,prior=LM22) 
  
  pi.post<-out[[1]]
  colnames(pi.post)<-colnames(LM22)
  rownames(pi.post)<-colnames(data)
  

  # -- Correlation with Flow Cytometry data
  DIR<-str_replace(dirname(rstudioapi::getSourceEditorContext()$path),"GSE107990","Flow_cytometry")
  
  flow<-read.table(paste0(DIR,"/GSE107990.csv"),sep=",",fill=TRUE,header=TRUE,row.names=1)
  mg<-match(substr(rownames(pi.post), 4, 6),str_replace(str_replace(rownames(flow),"X",""),"_D0",""))
  pi.post<-pi.post[!is.na(mg),]
  flow<-flow[mg[!is.na(mg)],]
  
  stats<-function(flow,pi.post){
    flow<-flow/100
    corr<-MSE<-NULL
    for (s in 1:dim(flow)[2]){
      corr<-c(corr,cor(flow[,s],pi.post[,s],method="spearman"))
      MSE<-c(MSE,mean((flow[,s]-pi.post[,s])^2))
    }
    X<-cbind(corr,MSE)
    X<-rbind(c(cor(c(flow),c(pi.post),method="spearman"),mean((c(flow)-c(pi.post))^2)),X)
    colnames(X)<-c("Correlation","MSE")
    rownames(X)<-c("All","CD8 T Cells","B Cells","Monocytes","CD4 T Cells")
    return(X)
  }
  
  stats.bayesdebulk<-stats(cbind(flow[,"T.CD8" ],flow[,"B.Naive" ]+flow[,"B.Memory"],flow[, "Monocytes"],flow[,"T.CD4"]),cbind(pi.post[,"T.cells.CD8"],pi.post[,"B.cells.naive" ]+pi.post[,"B.cells.memory"],
                                                                                                                               pi.post[,"Monocytes"],pi.post[,"T.cells.CD4.memory.activated" ]+pi.post[, "T.cells.CD4.memory.resting"  ]+pi.post[,"T.cells.CD4.naive" ]))
  