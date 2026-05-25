
#############
rm(list = ls())
library(reshape2)
library(tidyr)
library(dplyr)
setwd("D:/data/Ecotyper-lung/network")

jaccard<-read.csv("jaccard_matrix.txt",stringsAsFactors = F,header = T,sep = "\t")
eco<-read.csv("D:/data/Ecotyper-lung/DiscoveryOutput/Ecotypes/ecotypes.txt",stringsAsFactors = F,header = T,sep = "\t")

eco$cellstate<-paste0(eco$CellType,"_",eco$State)
E1_jac<-jaccard[which(rownames(jaccard)%in%eco[which(eco$Ecotype=="E1"),6]),which(colnames(jaccard)%in%eco[which(eco$Ecotype=="E1"),6])]
# 转换为数据框
E1_jac <- as.data.frame(E1_jac)
E1_jac$source <- rownames(E1_jac)

# 转换为长格式并应用所有过滤条件
E1_net <- E1_jac %>%
  pivot_longer(
    cols = -source,
    names_to = "target",
    values_to = "value"
  ) %>%
  # 条件1: 去除0值
  filter(value != 0) %>%
  # 条件2: 去除自连接
  filter(source != target) %>%
  # 条件3: 去除反向连接 - 创建规范化的边表示
  rowwise() %>%
  mutate(
    edge_key = paste(sort(c(source, target)), collapse = "|")
  ) %>%
  ungroup() %>%
  # 对每条边保留第一次出现（去除重复）
  distinct(edge_key, .keep_all = TRUE) %>%
  # 移除辅助列并重新排序
  select(source, target, value) %>%
  arrange(source, target)
#E1_net$source<-sub("_.*","",E1_net$source)
#E1_net$target<-sub("_.*","",E1_net$target)
E1_node<-eco[which(eco$Ecotype=="E1"),c(6,1,2)]
write.table(E1_net,file = "E1_net.txt",sep = "\t",row.names = F,quote = F)
write.table(E1_node,file = "E1_node.txt",sep = "\t",row.names = F,quote = F)


###------------------------E2
E2_jac<-jaccard[which(rownames(jaccard)%in%eco[which(eco$Ecotype=="E2"),6]),which(colnames(jaccard)%in%eco[which(eco$Ecotype=="E2"),6])]
# 转换为数据框
E2_jac <- as.data.frame(E2_jac)
E2_jac$source <- rownames(E2_jac)

# 转换为长格式并应用所有过滤条件
E2_net <- E2_jac %>%
  pivot_longer(
    cols = -source,
    names_to = "target",
    values_to = "value"
  ) %>%
  # 条件1: 去除0值
  filter(value != 0) %>%
  # 条件2: 去除自连接
  filter(source != target) %>%
  # 条件3: 去除反向连接 - 创建规范化的边表示
  rowwise() %>%
  mutate(
    edge_key = paste(sort(c(source, target)), collapse = "|")
  ) %>%
  ungroup() %>%
  # 对每条边保留第一次出现（去除重复）
  distinct(edge_key, .keep_all = TRUE) %>%
  # 移除辅助列并重新排序
  select(source, target, value) %>%
  arrange(source, target)
#E2_net$source<-sub("_.*","",E2_net$source)
#E2_net$target<-sub("_.*","",E2_net$target)
E2_node<-eco[which(eco$Ecotype=="E2"),c(6,1,2)]
write.table(E2_net,file = "E2_net.txt",sep = "\t",row.names = F,quote = F)
write.table(E2_node,file = "E2_node.txt",sep = "\t",row.names = F,quote = F)

#-------------------E3
E3_jac<-jaccard[which(rownames(jaccard)%in%eco[which(eco$Ecotype=="E3"),6]),which(colnames(jaccard)%in%eco[which(eco$Ecotype=="E3"),6])]
# 转换为数据框
E3_jac <- as.data.frame(E3_jac)
E3_jac$source <- rownames(E3_jac)

# 转换为长格式并应用所有过滤条件
E3_net <- E3_jac %>%
  pivot_longer(
    cols = -source,
    names_to = "target",
    values_to = "value"
  ) %>%
  # 条件1: 去除0值
  filter(value != 0) %>%
  # 条件2: 去除自连接
  filter(source != target) %>%
  # 条件3: 去除反向连接 - 创建规范化的边表示
  rowwise() %>%
  mutate(
    edge_key = paste(sort(c(source, target)), collapse = "|")
  ) %>%
  ungroup() %>%
  # 对每条边保留第一次出现（去除重复）
  distinct(edge_key, .keep_all = TRUE) %>%
  # 移除辅助列并重新排序
  select(source, target, value) %>%
  arrange(source, target)
#E3_net$source<-sub("_.*","",E3_net$source)
#E3_net$target<-sub("_.*","",E3_net$target)
E3_node<-eco[which(eco$Ecotype=="E3"),c(6,1,2)]
write.table(E3_net,file = "E3_net.txt",sep = "\t",row.names = F,quote = F)
write.table(E3_node,file = "E3_node.txt",sep = "\t",row.names = F,quote = F)

#---------------------E4
E4_jac<-jaccard[which(rownames(jaccard)%in%eco[which(eco$Ecotype=="E4"),6]),which(colnames(jaccard)%in%eco[which(eco$Ecotype=="E4"),6])]
# 转换为数据框
E4_jac <- as.data.frame(E4_jac)
E4_jac$source <- rownames(E4_jac)

# 转换为长格式并应用所有过滤条件
E4_net <- E4_jac %>%
  pivot_longer(
    cols = -source,
    names_to = "target",
    values_to = "value"
  ) %>%
  # 条件1: 去除0值
  filter(value != 0) %>%
  # 条件2: 去除自连接
  filter(source != target) %>%
  # 条件3: 去除反向连接 - 创建规范化的边表示
  rowwise() %>%
  mutate(
    edge_key = paste(sort(c(source, target)), collapse = "|")
  ) %>%
  ungroup() %>%
  # 对每条边保留第一次出现（去除重复）
  distinct(edge_key, .keep_all = TRUE) %>%
  # 移除辅助列并重新排序
  select(source, target, value) %>%
  arrange(source, target)
#E4_net$source<-sub("_.*","",E4_net$source)
#E4_net$target<-sub("_.*","",E4_net$target)
E4_node<-eco[which(eco$Ecotype=="E4"),c(6,1,2)]
write.table(E4_net,file = "E4_net.txt",sep = "\t",row.names = F,quote = F)
write.table(E4_node,file = "E4_node.txt",sep = "\t",row.names = F,quote = F)

#---------------------E5
E5_jac<-jaccard[which(rownames(jaccard)%in%eco[which(eco$Ecotype=="E5"),6]),which(colnames(jaccard)%in%eco[which(eco$Ecotype=="E5"),6])]
# 转换为数据框
E5_jac <- as.data.frame(E5_jac)
E5_jac$source <- rownames(E5_jac)

# 转换为长格式并应用所有过滤条件
E5_net <- E5_jac %>%
  pivot_longer(
    cols = -source,
    names_to = "target",
    values_to = "value"
  ) %>%
  # 条件1: 去除0值
  filter(value != 0) %>%
  # 条件2: 去除自连接
  filter(source != target) %>%
  # 条件3: 去除反向连接 - 创建规范化的边表示
  rowwise() %>%
  mutate(
    edge_key = paste(sort(c(source, target)), collapse = "|")
  ) %>%
  ungroup() %>%
  # 对每条边保留第一次出现（去除重复）
  distinct(edge_key, .keep_all = TRUE) %>%
  # 移除辅助列并重新排序
  select(source, target, value) %>%
  arrange(source, target)
#E5_net$source<-sub("_.*","",E5_net$source)
#E5_net$target<-sub("_.*","",E5_net$target)
E5_node<-eco[which(eco$Ecotype=="E5"),c(6,1,2)]
write.table(E5_net,file = "E5_net.txt",sep = "\t",row.names = F,quote = F)
write.table(E5_node,file = "E5_node.txt",sep = "\t",row.names = F,quote = F)

#---------------------E6
E6_jac<-jaccard[which(rownames(jaccard)%in%eco[which(eco$Ecotype=="E6"),6]),which(colnames(jaccard)%in%eco[which(eco$Ecotype=="E6"),6])]
# 转换为数据框
E6_jac <- as.data.frame(E6_jac)
E6_jac$source <- rownames(E6_jac)

# 转换为长格式并应用所有过滤条件
E6_net <- E6_jac %>%
  pivot_longer(
    cols = -source,
    names_to = "target",
    values_to = "value"
  ) %>%
  # 条件1: 去除0值
  filter(value != 0) %>%
  # 条件2: 去除自连接
  filter(source != target) %>%
  # 条件3: 去除反向连接 - 创建规范化的边表示
  rowwise() %>%
  mutate(
    edge_key = paste(sort(c(source, target)), collapse = "|")
  ) %>%
  ungroup() %>%
  # 对每条边保留第一次出现（去除重复）
  distinct(edge_key, .keep_all = TRUE) %>%
  # 移除辅助列并重新排序
  select(source, target, value) %>%
  arrange(source, target)
#E6_net$source<-sub("_.*","",E6_net$source)
#E6_net$target<-sub("_.*","",E6_net$target)
E6_node<-eco[which(eco$Ecotype=="E6"),c(6,1,2)]
write.table(E6_net,file = "E6_net.txt",sep = "\t",row.names = F,quote = F)
write.table(E6_node,file = "E6_node.txt",sep = "\t",row.names = F,quote = F)
