
##############
rm(list = ls())
library(GEOquery)
library(reshape2)
library(ggpmisc)
library(ggpubr)
library(cowplot)
library(ggplot2)
library(dplyr)
require(magrittr)
library(forcats)
library(Hmisc)
library(scales)

setwd("D:/data/Ecotyper-lung")
#TCGA-LUAD
expr<-read.table("./Recovery/bulk/TCGA-LUAD.txt",sep = "\t",header = T)
phe<-read.table("./Recovery/bulk/TCGA-LUAD_annotation.txt",sep = "\t",header = T)
rownames(phe)<-phe[,1]
phe_df<-phe[,-1]
rownames(expr)<-expr[,1]
exp<-expr[,-1]
expr_TF<-exp[which(rownames(exp)%in%c('RBBP5','VEZF1','EGR3','PBX3','FOS','MAZ','SP8','MECP2','E2F4','ESRRA')),]


os_all<-phe_df[,c('overall.survival.month',
                  'overall.survival.status')]
colnames(os_all)<-c("times","status")
os_all$status <- as.character(os_all$status)
os_all$status[which(os_all$status=="alive")]<-0
os_all$status[which(os_all$status=="dead")]<-1
os_all$status<-as.numeric(os_all$status)
os_all$times<- as.numeric(gsub('[>< ]', '', os_all$times))
os_TF<-cbind(os_all,t(expr_TF))
for (i in 3:ncol(os_TF)) {
  os_TF[,i]<-as.numeric(os_TF[,i])
}

TF_data<-os_TF[,c(1,2)]
TF_data<-na.omit(TF_data)
for (i in 3:ncol(os_TF)) {
  dataA<-os_TF[,c(1,2,i)]
  dataB<-na.omit(dataA)
  gene<-colnames(dataB)[3]
  colnames(dataB)[3]<-"Expression"
  sur.cut <- surv_cutpoint(dataB,time="times",event="status",variables="Expression",minprop=0.3)
  summary(sur.cut)
  sur.cat <- surv_categorize(sur.cut)
  TF_data<-cbind(TF_data,sur.cat[,3])
  colnames(TF_data)[i]<-gene
}

write.table(TF_data,file = "./TF/TF_surdata_TCGA-LUAD.txt",sep = "\t",col.names = T,row.names = T)

#TCGA-LUSC
expr<-read.table("./Recovery/bulk/TCGA-LUSC.txt",sep = "\t",header = T)
phe<-read.table("./Recovery/bulk/TCGA-LUSC_annotation.txt",sep = "\t",header = T)
rownames(phe)<-phe[,1]
phe_df<-phe[,-1]
rownames(expr)<-expr[,1]
exp<-expr[,-1]
expr_TF<-exp[which(rownames(exp)%in%c('RBBP5','VEZF1','EGR3','PBX3','FOS','MAZ','SP8','MECP2','E2F4','ESRRA')),]


os_all<-phe_df[,c('overall.survival.month',
                  'overall.survival.status')]
colnames(os_all)<-c("times","status")
os_all$status <- as.character(os_all$status)
os_all$status[which(os_all$status=="alive")]<-0
os_all$status[which(os_all$status=="dead")]<-1
os_all$status<-as.numeric(os_all$status)
os_all$times<- as.numeric(gsub('[>< ]', '', os_all$times))
os_TF<-cbind(os_all,t(expr_TF))
for (i in 3:ncol(os_TF)) {
  os_TF[,i]<-as.numeric(os_TF[,i])
}

TF_data<-os_TF[,c(1,2)]
TF_data<-na.omit(TF_data)
for (i in 3:ncol(os_TF)) {
  dataA<-os_TF[,c(1,2,i)]
  dataB<-na.omit(dataA)
  gene<-colnames(dataB)[3]
  colnames(dataB)[3]<-"Expression"
  sur.cut <- surv_cutpoint(dataB,time="times",event="status",variables="Expression",minprop=0.3)
  summary(sur.cut)
  sur.cat <- surv_categorize(sur.cut)
  TF_data<-cbind(TF_data,sur.cat[,3])
  colnames(TF_data)[i]<-gene
}

write.table(TF_data,file = "./TF/TF_surdata_TCGA-LUSC.txt",sep = "\t",col.names = T,row.names = T)

#GSE68465
expr<-read.table("./Recovery/bulk/GSE68465.txt",sep = "\t",header = T)
phe<-read.table("./Recovery/bulk/GSE68465_annotation.txt",sep = "\t",header = T)
rownames(phe)<-phe[,1]
phe_df<-phe[,-1]
rownames(expr)<-expr[,1]
exp<-expr[,-1]
expr_TF<-exp[which(rownames(exp)%in%c('RBBP5','VEZF1','EGR3','PBX3','FOS','MAZ','SP8','MECP2','E2F4','ESRRA')),]


os_all<-phe_df[,c('overall.survival.month',
                  'overall.survival.status')]
colnames(os_all)<-c("times","status")
os_all$status <- as.character(os_all$status)
os_all$status[which(os_all$status=="alive")]<-0
os_all$status[which(os_all$status=="dead")]<-1
os_all$status<-as.numeric(os_all$status)
os_all$times<- as.numeric(gsub('[>< ]', '', os_all$times))
os_TF<-cbind(os_all,t(expr_TF))
for (i in 3:ncol(os_TF)) {
  os_TF[,i]<-as.numeric(os_TF[,i])
}

TF_data<-os_TF[,c(1,2)]
TF_data<-na.omit(TF_data)
for (i in 3:ncol(os_TF)) {
  dataA<-os_TF[,c(1,2,i)]
  dataB<-na.omit(dataA)
  gene<-colnames(dataB)[3]
  colnames(dataB)[3]<-"Expression"
  sur.cut <- surv_cutpoint(dataB,time="times",event="status",variables="Expression",minprop=0.3)
  summary(sur.cut)
  sur.cat <- surv_categorize(sur.cut)
  TF_data<-cbind(TF_data,sur.cat[,3])
  colnames(TF_data)[i]<-gene
}

write.table(TF_data,file = "./TF/TF_surdata_GSE68465.txt",sep = "\t",col.names = T,row.names = T)

