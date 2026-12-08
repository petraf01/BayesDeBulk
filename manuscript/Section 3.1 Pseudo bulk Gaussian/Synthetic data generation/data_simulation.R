library(ggplot2)
library(gtools)
sim.num<-1
set.seed(1)

setwd(dirname(rstudioapi::getSourceEditorContext()$path))

# --- simulate data
K<-10  #  --- number of cells
p<-200 # -- number of genes
n<-50  # -- number of patients
rep<-10
n.gene<-20
n.fold<-matrix(sample(seq(1,3,.1),n.gene*K,replace=TRUE),n.gene,K) # -- nfold changing across genes and K component
noise<-0.5

cell.rep<-5 # -- for each type of cell how many replicate
index<-NULL
mu<-sigma<-list(NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL)
mean.final<-NULL
for (k in 1:K) { # -- samples mu upregulated in each class
  index.sample<-sample(p,n.gene,replace = FALSE)
  index[[k]]<-index.sample
  
  mu.s<-rnorm(p,0,.5)
  mu.s[index[[k]]]<-rnorm(length(index[[k]]),n.fold[,k],.5)
  mu[[k]]<-mu.s # -- mean for each cmponent
  
  mean.final<-cbind(mean.final,mu[[k]])
}

# -- build index matrix
index.matrix<-c(NULL,NULL,NULL)
for (s in 2:K){
  for (k in 1:(s-1)) {
    index.s<-c(NULL,NULL,NULL)
    mg<-match(index[[s]],index[[k]])
    gene<-index[[s]][is.na(mg)]
    if (length(gene)>0) index.s<-rbind(index.s,cbind(rep(s,length(gene)),rep(k,length(gene)),gene))
    
    mg<-match(index[[k]],index[[s]])
    gene<-index[[k]][is.na(mg)]
    if (length(gene)>0) index.s<-rbind(index.s,cbind(rep(k,length(gene)),rep(s,length(gene)),gene))
    
    index.matrix<-rbind(index.matrix,index.s)
  }
}

#-- heatmap of mean
library(ComplexHeatmap)
colnames(mean.final)<-paste("Cell",seq(1,K))
ht1=Heatmap(mean.final,
            # col = colorRamp2(c(seq(-3,-.8,length=100),seq(-.79,.79,length=100),seq(.8,3,length=100)), 
            #                   colorRampPalette(brewer.pal(9, "RdBu"))(300)[seq(300,1)]),
            show_row_names=TRUE,show_column_names=TRUE,column_dend_reorder=FALSE,show_column_dend=FALSE,row_dend_reorder=FALSE,
            column_dend_height=unit(1, "mm"),
            row_names_gp = gpar(fontsize = 8),cluster_columns = FALSE,cluster_rows =TRUE,
            gap = unit(10, "mm"),
            #            top_annotation=ha,
            heatmap_legend_param = list(title = " ",legend_direction = "vertical",
                                        legend_width = unit(6, "cm"),
                                        legend_height = unit(4, "cm")))


pdf(paste0("Synthetic Data/Cell_",K,"_p",p,"_n",n,"_fold_differ/noise_",noise,"/Sim_",sim.num,".pdf"),width=5,height=5)
draw(ht1, heatmap_legend_side = "left", annotation_legend_side="left",newpage=FALSE)
dev.off()

# -- sample peoportion
pi<-rdirichlet(n,alpha=rep(1/2,K))

df<-data.frame(percentage=c(pi),class=paste("Cell",rep(seq(1,K),each=dim(pi)[1])))
pdf(paste0("Synthetic Data/Cell_",K,"_p",p,"_n",n,"_fold_differ/noise_",noise,"/Percentage_Sim_",sim.num,".pdf"),width=5,height=4)
ggplot(df,aes(x=percentage,factor=class))+geom_histogram()+facet_wrap(~class)+xlab(" ")+ylab(" ")+
theme_bw()+
  theme(text=element_text(size=9,color = "black",face = "bold"))+
  theme(axis.text.x = element_text( hjust = 1,size=8,color = "black",face = "bold",angle=0))+
  theme(axis.text.y = element_text( hjust = 1,size=8,color = "black",face = "bold"))+
  theme(plot.title=element_text(size=9),strip.text = element_text(size = 14),
        axis.title = element_text( size = 11, face = "bold" ))+
  theme(strip.text.x = element_text(size = 11))+theme(plot.margin = unit(c(.1,.5,.05,.1), "lines"))+
  theme(strip.background = element_blank())
dev.off()

# -- simulate data from Gaussian distribution
Y<-matrix(rnorm(p*n*rep,0,noise),p,n*rep)

total.mu<-NULL
for (rep in 1:10){
  for (i in 1:n) {
  mu.i<-0
  for (k in 1:K) {
  mu.i<-mu.i+as.matrix(pi[i,k])%*%rnorm(length(mu[[k]]),mean=mu[[k]],sd=.5)
  }
  total.mu<-rbind(total.mu,mu.i)
  }
}

total.mu<-t(total.mu)

for (r in 1:rep){ 

  if (noise!=0) Y[,seq((r-1)*n+1,r*n)]<- total.mu[,seq((r-1)*n+1,r*n)]  +Y[,seq((r-1)*n+1,r*n)] 
  if (noise==0) Y[,seq((r-1)*n+1,r*n)]<- total.mu[,seq((r-1)*n+1,r*n)] 
  
}
pi.true<-pi

colnames(mean.final)<-paste("Cell",seq(1,K))
rownames(mean.final)<-paste("Gene",seq(1,p))

save(Y,index.matrix,noise,index,mu,index,n.fold,pi,pi.true,K,mean.final,n,rep,n.gene,p,file=paste0("Synthetic Data/Cell_",K,"_p",p,"_n",n,"_fold_differ/noise_",noise,"/Sim_",sim.num,".rda"))

