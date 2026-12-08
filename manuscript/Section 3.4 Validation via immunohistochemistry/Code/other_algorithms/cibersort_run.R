source("/Volumes/GoogleDrive/My Drive/Repulsive Mixtures/bulk/Code/Synthetic/cibersort_function.R")


DIR<-paste0("~/Google Drive/My Drive/PTRC/other_deconvolution/cibersort/")
  
cibersort.pro<-CIBERSORT(sig_matrix="~/Google Drive/My Drive/Repulsive Mixtures/bulk/LM22.tsv", 
                                  mixture_file="~/Google Drive/My Drive/PTRC/other_deconvolution/proteome_data_xcell.tsv", 
                                  perm=100, QN=FALSE, absolute=FALSE)
    
setwd("~/Google Drive/My Drive/PTRC/other_deconvolution/cibersort/")
save(cibersort.pro,file=paste0("~/Google Drive/My Drive/PTRC/other_deconvolution/cibersort/Cibersort_proteome.rda"))

cibersort.rna<-CIBERSORT(sig_matrix="~/Google Drive/My Drive/Repulsive Mixtures/bulk/LM22.tsv", 
                         mixture_file="~/Google Drive/My Drive/PTRC/other_deconvolution/rna_data_xcell.tsv", 
                         perm=100, QN=FALSE, absolute=FALSE)

save(cibersort.rna,file=paste0("~/Google Drive/My Drive/PTRC/other_deconvolution/cibersort/Cibersort_rna.rda"))

# --- compare RNA/proteome deconvolution
rownames(cibersort.rna)<-str_replace(str_replace(str_replace(str_replace(str_replace(rownames(cibersort.rna),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-")
rownames(cibersort.pro)<-str_replace(str_replace(str_replace(str_replace(str_replace(rownames(cibersort.pro),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-"),"[[.]]","-")

mg<-match(rownames(cibersort.rna),rownames(cibersort.pro))
cibersort.pro<-cibersort.pro[mg,]

library(psych)
X <- corr.test(cibersort.pro,cibersort.rna, method="spearman", adjust="none")

df<-data.frame(value=diag(X$r),cell=colnames(cibersort.rna))
pdf("~/Google Drive/My Drive/PTRC/other_deconvolution/cibersort/comparison_RNA_proteome.pdf",width=3.5,height=5)
ggplot(df,aes(cell,value))+geom_point()+theme_bw()+coord_flip()
dev.off()

