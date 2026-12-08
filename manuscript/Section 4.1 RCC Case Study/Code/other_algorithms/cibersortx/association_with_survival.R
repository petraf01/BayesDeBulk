# PBMC data used in cibersort paper
# -- load function
library(ggplot2)
library(survival)
library(stringr)
library(survminer)

# -- load repulsive results
file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersortx/CIBERSORTx_Job51_Results.txt"
cibersort<-read.table(file,sep="\t",header=TRUE,row.names=1)

mean.post<-cibersort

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

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersortx/cibersort_associaiton_PFS.rda"#load(file="~/Box Sync/Repulsive Mixtures/bulk/real data/nonCCRCC/results_ccRCC_and_nonccrcc_v4.rda")
save(coeff,pvalue,file=file)

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersort/Plot_cibersort_results_scrna.pdf"#load(file="~/Box Sync/Repulsive Mixtures/bulk/real data/nonCCRCC/results_ccRCC_and_nonccrcc_v4.rda")
pdf(file,width=4,height=5)
df<-data.frame(value=(sign(coeff[1,])* -log(pvalue[1,],10)),names=colnames(mean.post))
ggplot(df,aes(names,value))+geom_point()+theme_bw()+coord_flip()
dev.off()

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

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersortx/cibersort_associaiton_PFS_only_ccrcc.rda"#load(file="~/Box Sync/Repulsive Mixtures/bulk/real data/nonCCRCC/results_ccRCC_and_nonccrcc_v4.rda")
save(coeff,pvalue,file=file)

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersort/Plot_cibersort_results_only_ccrcc.pdf"#load(file="~/Box Sync/Repulsive Mixtures/bulk/real data/nonCCRCC/results_ccRCC_and_nonccrcc_v4.rda")
pdf(file,width=4,height=5)
df<-data.frame(value=c(sign(coeff)* -log(pvalue,10)),names=colnames(mean.post))
ggplot(df,aes(names,value))+geom_point()+theme_bw()+coord_flip()
dev.off()

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersort/Plot_cibersort_results_bubble_only_ccrcc.pdf"
pdf(file,width=4,height=5)
df<-data.frame(pvalue= -log(pvalue.adj,10),hazard=coeff,names=colnames(mean.post),number=as.factor(rep(1,length(pvalue.adj))))
sizeRange <- c(0,1)

ggplot(df, aes(x = number, y = names)) + 
  geom_point(aes(size = pvalue, fill = coeff), alpha = 0.75, shape = 21) + 
  scale_size(range = sizeRange, name="index")+
  scale_fill_gradient2(low = "blue4",
                       mid = "white",
                       high = "brown4",
                       midpoint = 0)+
  labs( x= "", y = "", size = "-log10 Adjusted P-value", fill = "")  + 
  theme(legend.key=element_blank(), 
        axis.text.x = element_text(colour = "black", size = 12, face = "bold", angle = 40, vjust = 1, hjust = 1), 
        axis.text.y = element_text(colour = "black", face = "bold", size = 12), 
        legend.text = element_text(size = 10, face ="bold", colour ="black"), 
        legend.title = element_text(size = 12, face = "bold"), 
        panel.background = element_blank(), panel.border = element_rect(colour = "black", fill = NA, size = 1.2), 
        legend.position = "right") +  theme(strip.text.x = element_text(size = 14))+
  scale_y_discrete(limits = rev(levels(df$comparison)))
dev.off()



# -- only nonccrcc
# --- cox regression

coeff<-pvalue<-matrix(NA,1,dim(mean.post)[2])
for (s in 1:dim(mean.post)[2]){
  if (!is.na(sd(mean.post[!is.na(OS) & !is.na(time),s])) & (sd(mean.post[!is.na(OS) & !is.na(time),s]))!=0){
    mean.post[!is.na(OS) & !is.na(time),s]<-(mean.post[!is.na(OS) & !is.na(time),s]-mean(mean.post[!is.na(OS) & !is.na(time),s]))/sd(mean.post[!is.na(OS) & !is.na(time),s])
    data<-data.frame(y=OS[!is.na(OS) & !is.na(time)],Time=time[!is.na(OS)& !is.na(time)],
                     cell=mean.post[!is.na(OS) & !is.na(time),s],tumor=(tumor))
    data<-data[data$tumor!="ccRCC",]
    coxph.fit<-coxph(Surv(Time,y)~ cell ,data)
    fit<-summary(coxph.fit)$coefficient
    
    coeff[1,s]<-cbind(fit[1,1])
    pvalue[1,s]<-cbind(fit[1,5])
    
  }
}

pvalue.adj<-p.adjust(pvalue,method="bonferroni",n=length(pvalue))
colnames(coeff)<-colnames(pvalue)<-colnames(mean.post)

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersort/cibersort_associaiton_PFS_only_nonccrcc.rda"#load(file="~/Box Sync/Repulsive Mixtures/bulk/real data/nonCCRCC/results_ccRCC_and_nonccrcc_v4.rda")
save(coeff,pvalue,file=file)

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersort/Plot_cibersort_results_only_nonccrcc.pdf"#load(file="~/Box Sync/Repulsive Mixtures/bulk/real data/nonCCRCC/results_ccRCC_and_nonccrcc_v4.rda")
pdf(file,width=4,height=5)
df<-data.frame(value=c(sign(coeff)* -log(pvalue,10)),names=colnames(mean.post))
ggplot(df,aes(names,value))+geom_point()+theme_bw()+coord_flip()
dev.off()

file="~/Google Drive/My Drive/Repulsive Mixtures/bulk/real data/nonCCRCC/other_deconvolution/cibersort/Plot_cibersort_results_bubble_only_nonccrcc.pdf"
pdf(file,width=4,height=5)
df<-data.frame(pvalue= -log(pvalue.adj,10),hazard=coeff,names=colnames(mean.post),number=as.factor(rep(1,length(pvalue.adj))))
sizeRange <- c(0,1)

ggplot(df, aes(x = number, y = names)) + 
  geom_point(aes(size = pvalue, fill = coeff), alpha = 0.75, shape = 21) + 
  scale_size(range = sizeRange, name="index")+
  scale_fill_gradient2(low = "blue4",
                       mid = "white",
                       high = "brown4",
                       midpoint = 0)+
  labs( x= "", y = "", size = "-log10 Adjusted P-value", fill = "")  + 
  theme(legend.key=element_blank(), 
        axis.text.x = element_text(colour = "black", size = 12, face = "bold", angle = 40, vjust = 1, hjust = 1), 
        axis.text.y = element_text(colour = "black", face = "bold", size = 12), 
        legend.text = element_text(size = 10, face ="bold", colour ="black"), 
        legend.title = element_text(size = 12, face = "bold"), 
        panel.background = element_blank(), panel.border = element_rect(colour = "black", fill = NA, size = 1.2), 
        legend.position = "right") +  theme(strip.text.x = element_text(size = 14))+
  scale_y_discrete(limits = rev(levels(df$comparison)))
dev.off()