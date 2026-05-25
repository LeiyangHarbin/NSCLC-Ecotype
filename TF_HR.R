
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
expr<-read.table("lung_cancer_gpl570_combat_intersect_for_EcoTyper.txt",sep = "\t")
phe<-read.table("lung_cancer_gpl570_combat_intersect_EcoTyper_annotation.txt",sep = "\t")
rownames(phe)<-phe[,1]
colnames(phe)<-phe[1,]
phe_df<-phe[-1,]
phe_df<-phe_df[,-1]
rownames(expr)<-expr[,1]
colnames(expr)<-expr[1,]
exp<-expr[-1,]
exp<-exp[,-1]
expr_TF<-exp[which(rownames(exp)%in%c('RBBP5','VEZF1','EGR3','PBX3','FOS','MAZ','SP8','MECP2','E2F4','ESRRA')),]


os_all<-phe_df[,c(3,4)]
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

Coxoutput_random <- NULL
for (i in 3:ncol(os_TF)) {
  #cox<-coxph(Surv(times, status)~as.numeric(as.character(os_TF[,i]))>median(as.numeric(as.character(os_TF[,i]))),data=os_TF)
  cox<-coxph(Surv(times, status)~as.numeric(as.character(os_TF[,i]))>surv_cutpoint(os_TF,time = "times",event = "status",variables = paste0(colnames(os_TF)[i]),minprop=0.3)$cutpoint[1, "cutpoint"],data=os_TF)
  coxSummary = summary(cox)
  Coxoutput_random=rbind.data.frame(Coxoutput_random,
                                    data.frame(TF = colnames(os_TF)[i],
                                               HR = as.numeric(coxSummary$coefficients[,"exp(coef)"]),
                                               z=as.numeric(coxSummary$coefficients[,"z"]),
                                               pvalue=as.numeric(coxSummary$coefficients[,"Pr(>|z|)"]),
                                               lower=as.numeric(coxSummary$conf.int[,3]),
                                               upper=as.numeric(coxSummary$conf.int[,4]),
                                               stringsAsFactors = F))
}

Coxoutput_random$pvalue<-ifelse(Coxoutput_random$pvalue<0.05,"p<0.05","p>=0.05")
ggplot(data=Coxoutput_random, aes(y=TF),ylab=NA) + 
  coord_flip()+
  geom_errorbar(data = Coxoutput_random,aes(xmin = lower, xmax=upper), 
                color="red",
                width=0.2,
                position=position_dodge(0.9), 
                alpha = 1,
                size=1)  +theme(axis.text.y = element_blank())+
  theme_bw()+
  
  geom_point(data = Coxoutput_random,aes(x=HR, y=TF,color=pvalue),pch=19,position=position_dodge(0.9),size=4
             ) +
  scale_color_manual(values = c('#D6604D','#4393C3') )+ 
  theme(
    panel.grid.major = element_blank(),   
    panel.grid.minor = element_blank(),
    legend.position = c(0.2,0.75),
    legend.key.size = unit(0.2, "cm"),
    axis.title = element_text(size = 18,color = "black",face = "bold"),
    axis.text = element_text(size = 12,color = "black",face = "bold"),
    legend.title = element_text(size = 24,color = "black",face = "bold"),
    legend.text = element_text(size = 18,color = "black",face = "bold",margin = margin(l = 0)))+ 
  guides(color = guide_legend(
    override.aes = list(size = 8)  # 图例中点的大小
  )) +
  xlab("Harzard Ratio")+ylab("")+
  geom_vline(xintercept=1, linetype="dotted") 

ggsave("TF/TF_HR.pdf",width = 14,height = 6)
