library(MCPcounter)  

# -- load global
load(file="Data/Data.rda")

geneID<-proteome[,2]
data<-proteome[,-seq(1,9)]
rownames(data)<-geneID

ExampleEstimates=MCPcounter.estimate(data,featuresType="HUGO_symbols")
mcpcounter<-ExampleEstimates

