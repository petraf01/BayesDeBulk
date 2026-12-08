# PBMC data used in cibersort paper
# -- load function
library(ggplot2)
library(survival)
library(stringr)
library(survminer)

# -- load repulsive results
load(paste0("/Users/petraf01/Library/CloudStorage/GoogleDrive-francescaptrl5@gmail.com/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/plier/plier.rda"))
mean.post<-t(fit$B)

pdf(paste0("/Users/petraf01/Library/CloudStorage/GoogleDrive-francescaptrl5@gmail.com/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/plier/B.pdf"),width=6,height=6)
heatmap(fit$B)
dev.off()

pdf(paste0("/Users/petraf01/Library/CloudStorage/GoogleDrive-francescaptrl5@gmail.com/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/plier/U.pdf"),width=6,height=6)
heatmap(fit$U)
dev.off()

clinical<-read.table("~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/col_annot_meta_20220526.tsv",header=TRUE,sep="\t")

mg<-match(str_replace(str_replace(rownames(mean.post),"[[.]]","-"),"[[.]]","-"),clinical[,2])
clinical<-clinical[mg,]

x<-clinical[,"tumorClass"]

# -- load clinical data
clinical<-read.table("~/Google Drive/My Drive/Pan_Cancer_Immune/Data/clinical_Pan-cancer.July2022.tsv",sep="\t",fill=TRUE,header=TRUE)
mg<-match(str_replace(str_replace(rownames(mean.post),".T",""),"[[.]]","-"),clinical[,"case_id"])

clinical<-clinical[mg[!is.na(mg)],]
mean.post<-mean.post[!is.na(mg),]
tumor<-x[!is.na(mg)]

time<-as.numeric(clinical[,"Overall.survival..days" ])
OS<-as.numeric(as.character(clinical[,"Survival.status..1..dead..0..alive."]))

type="PFS"
if (type=="PFS"){
  PFS<-as.numeric(as.character(clinical[,"Recurrence.status..1..yes..0..no."]))
  time.pfs<-as.numeric(as.character(clinical[,"Recurrence.free.survival..days" ]))
  
  #  cbind(PFS,time.pfs,OS,time)
  
  index<-(is.na(time.pfs) | is.na(PFS)) # -- if time of recurrence is NA use overall survival
  time.pfs[index]<-time[index]
  PFS[index]<-OS[index]
  
#  print(cbind(PFS,time.pfs,OS,time))
  
  OS<-PFS
  time<-time.pfs
}

# --- cox regression
coeff<-pvalue<-matrix(NA,2,dim(mean.post)[2])
for (s in 1:dim(mean.post)[2]){
  if (!is.na(sd(mean.post[!is.na(OS) & !is.na(time),s])) & (sd(mean.post[!is.na(OS) & !is.na(time),s]))!=0){
  mean.post[!is.na(OS) & !is.na(time),s]<-(mean.post[!is.na(OS) & !is.na(time),s]-mean(mean.post[!is.na(OS) & !is.na(time),s]))/sd(mean.post[!is.na(OS) & !is.na(time),s])
  data<-data.frame(y=OS[!is.na(OS) & !is.na(time)],Time=time[!is.na(OS)& !is.na(time)],
                 cell=mean.post[!is.na(OS) & !is.na(time),s],tumor=(tumor))
data$tumor[data$tumor!="ccRCC"]<-"nnccRCC"
coxph.fit<-coxph(Surv(Time,y)~ cell + tumor  ,data)
fit<-summary(coxph.fit)$coefficient

coeff[,s]<-cbind(fit[,1])
pvalue[,s]<-cbind(fit[,5])

}
}
colnames(coeff)<-colnames(pvalue)<-colnames(mean.post)

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/plier/plier_associaiton_PFS.rda"
save(coeff,pvalue,file=file)


# -- only ccrcc
# --- cox regression

coeff<-pvalue<-matrix(NA,1,dim(mean.post)[2])
for (s in 1:dim(mean.post)[2]){
  if (!is.na(sd(mean.post[!is.na(OS) & !is.na(time),s])) & (sd(mean.post[!is.na(OS) & !is.na(time),s]))!=0){
    mean.post[!is.na(OS) & !is.na(time),s]<-(mean.post[!is.na(OS) & !is.na(time),s]-mean(mean.post[!is.na(OS) & !is.na(time),s]))/sd(mean.post[!is.na(OS) & !is.na(time),s])
    data<-data.frame(y=OS[!is.na(OS) & !is.na(time)],Time=time[!is.na(OS)& !is.na(time)],
                     cell=mean.post[!is.na(OS) & !is.na(time),s],tumor=(tumor))
    data<-data[data$tumor=="ccRCC",]
    coxph.fit<-coxph(Surv(Time,y)~ cell ,data)
    fit<-summary(coxph.fit)$coefficient
    
    coeff[1,s]<-cbind(fit[1,1])
    pvalue[1,s]<-cbind(fit[1,5])
    
  }
}

pvalue.adj<-p.adjust(pvalue,method="bonferroni",n=length(pvalue))
colnames(coeff)<-colnames(pvalue)<-colnames(mean.post)

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/plier/plier_associaiton_PFS_only_ccrcc.rda"
save(coeff,pvalue,file=file)

