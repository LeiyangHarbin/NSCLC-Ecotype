
########
rm(list = ls())
library(umap)
library(ggplot2)
data_all<-read.csv("D:/data/Ecotyper-lung/lung_cancer_gpl570_combat_intersect_for_EcoTyper.txt",stringsAsFactors = F,header = T,sep = "\t")
setwd("D:/data/Ecotyper-lung/umap")
path<-'D:/data/Ecotyper-lung/DiscoveryOutput'
cell_name<-list.dirs(path,full.names = F,recursive = F)
cell_name<-cell_name[-5]
my_12color_palette <-c("#E41A71", "#379DB8", "#4DAF4A", "#984EA3", "#FF7F00", "#999999",  
    "#A65628", "#F781BF","#FFFF33", "#66C2A5", "#FC8D62", "#8DA0CB")
my_12color_palette<-rev(my_12color_palette)
##############B.cells
group<-read.csv(paste0(path,"/",cell_name[1],"/","state_assignment.txt"),stringsAsFactors = F,header = T,sep = "\t")
gene<-read.csv(paste0(path,"/",cell_name[1],"/","heatmap_data.txt"),stringsAsFactors = F,header = T,sep = "\t")
data<-t(gene)

labels<-group$State
cell_umap<-umap(data,metric = "euclidean")
data_plot<-data.frame(cell_umap$layout)
data_plot$label<-group$State
colnames(data_plot) <- c('X','Y','label') 

n_state<-length(table(group$State))
ggplot(data_plot, aes(x=X, y=Y, colour=label)) + 
  geom_point(size=4)+
  labs(title = paste0(cell_name[1],"\n","(n=",n_state,")"))+
  scale_colour_manual(values = my_12color_palette[1:n_state])+
  theme(  panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.title=element_blank(),
          panel.border = element_blank(),
          plot.title = element_text(hjust = 0.5),
          axis.line.x = element_line(color="black", size = 0.5),
          axis.line.y = element_line(color="black", size = 0.5),
          panel.background = element_blank())
ggsave(paste0(cell_name[1],"-umap.pdf"),height = 6,width = 6)

################CD4.T.cells
group<-read.csv(paste0(path,"/",cell_name[2],"/","state_assignment.txt"),stringsAsFactors = F,header = T,sep = "\t")
gene<-read.csv(paste0(path,"/",cell_name[2],"/","heatmap_data.txt"),stringsAsFactors = F,header = T,sep = "\t")
data<-t(gene)

labels<-group$State
cell_umap<-umap(data,metric = "euclidean")
data_plot<-data.frame(cell_umap$layout)
data_plot$label<-group$State
colnames(data_plot) <- c('X','Y','label') 

n_state<-length(table(group$State))
ggplot(data_plot, aes(x=X, y=Y, colour=label)) + 
  geom_point(size=4)+
  labs(title = paste0(cell_name[2],"\n","(n=",n_state,")"))+
  scale_colour_manual(values = my_12color_palette[1:n_state])+
  theme(  panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.title=element_blank(),
          panel.border = element_blank(),
          plot.title = element_text(hjust = 0.5),
          axis.line.x = element_line(color="black", size = 0.5),
          axis.line.y = element_line(color="black", size = 0.5),
          panel.background = element_blank())
ggsave(paste0(cell_name[2],"-umap.pdf"),height = 6,width = 6)

###################CD8.T.cells
group<-read.csv(paste0(path,"/",cell_name[3],"/","state_assignment.txt"),stringsAsFactors = F,header = T,sep = "\t")
gene<-read.csv(paste0(path,"/",cell_name[3],"/","heatmap_data.txt"),stringsAsFactors = F,header = T,sep = "\t")
data<-t(gene)

labels<-group$State
cell_umap<-umap(data,metric = "euclidean")
data_plot<-data.frame(cell_umap$layout)
data_plot$label<-group$State
colnames(data_plot) <- c('X','Y','label') 

n_state<-length(table(group$State))
ggplot(data_plot, aes(x=X, y=Y, colour=label)) + 
  geom_point(size=4)+
  labs(title = paste0(cell_name[3],"\n","(n=",n_state,")"))+
  scale_colour_manual(values = my_12color_palette[1:n_state])+
  theme(  panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.title=element_blank(),
          panel.border = element_blank(),
          plot.title = element_text(hjust = 0.5),
          axis.line.x = element_line(color="black", size = 0.5),
          axis.line.y = element_line(color="black", size = 0.5),
          panel.background = element_blank())
ggsave(paste0(cell_name[3],"-umap.pdf"),height = 6,width = 6)

########################Dendritic.cells
group<-read.csv(paste0(path,"/",cell_name[4],"/","state_assignment.txt"),stringsAsFactors = F,header = T,sep = "\t")
gene<-read.csv(paste0(path,"/",cell_name[4],"/","heatmap_data.txt"),stringsAsFactors = F,header = T,sep = "\t")
data<-t(gene)

labels<-group$State
cell_umap<-umap(data,metric = "euclidean")
data_plot<-data.frame(cell_umap$layout)
data_plot$label<-group$State
colnames(data_plot) <- c('X','Y','label') 

n_state<-length(table(group$State))
ggplot(data_plot, aes(x=X, y=Y, colour=label)) + 
  geom_point(size=4)+
  labs(title = paste0(cell_name[4],"\n","(n=",n_state,")"))+
  scale_colour_manual(values = my_12color_palette[1:n_state])+
  theme(  panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.title=element_blank(),
          panel.border = element_blank(),
          plot.title = element_text(hjust = 0.5),
          axis.line.x = element_line(color="black", size = 0.5),
          axis.line.y = element_line(color="black", size = 0.5),
          panel.background = element_blank())
ggsave(paste0(cell_name[4],"-umap.pdf"),height = 6,width = 6)

######################分别绘制其余细胞的UMAP
for (i in 5:length(cell_name)) {
  group<-read.csv(paste0(path,"/",cell_name[i],"/","state_assignment.txt"),stringsAsFactors = F,header = T,sep = "\t")
  gene<-read.csv(paste0(path,"/",cell_name[i],"/","heatmap_data.txt"),stringsAsFactors = F,header = T,sep = "\t")
  data<-t(gene)
  
  labels<-group$State
  cell_umap<-umap(data,metric = "euclidean")
  data_plot<-data.frame(cell_umap$layout)
  data_plot$label<-group$State
  colnames(data_plot) <- c('X','Y','label') 
  
  n_state<-length(table(group$State))
  ggplot(data_plot, aes(x=X, y=Y, colour=label)) + 
    geom_point(size=4)+
    labs(title = paste0(cell_name[i],"\n","(n=",n_state,")"))+
    scale_colour_manual(values = my_12color_palette[1:n_state])+
    theme(  panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            legend.title=element_blank(),
            panel.border = element_blank(),
            plot.title = element_text(hjust = 0.5),
            axis.line.x = element_line(color="black", size = 0.5),
            axis.line.y = element_line(color="black", size = 0.5),
            panel.background = element_blank())
  ggsave(paste0(cell_name[i],"-umap.pdf"),height = 6,width = 6)
  
}


#################汇总图
cell_name_B<-gsub("\\.", " ", cell_name)
plot_all<-data.frame()
for (i in 1:length(cell_name)) {
  group<-read.csv(paste0(path,"/",cell_name[i],"/","state_assignment.txt"),stringsAsFactors = F,header = T,sep = "\t")
  gene<-read.csv(paste0(path,"/",cell_name[i],"/","heatmap_data.txt"),stringsAsFactors = F,header = T,sep = "\t")
  data<-t(gene)
  
  labels<-group$State
  cell_umap<-umap(data,metric = "euclidean")
  data_plot<-data.frame(cell_umap$layout)
  data_plot$label<-group$State
  colnames(data_plot) <- c('X','Y','label') 
  data_plot$cell<-paste0(cell_name_B[i],"\n","(n=",length(table(group$State)),")")
  plot_all<-rbind(plot_all,data_plot)
}

ggplot(plot_all, aes(x=X, y=Y, colour=label)) + 
  geom_point(size=1.5)+
  labs(x="UMAP 1",y="UMAP 2")+
  facet_wrap(~ cell, ncol = 4) + 
  scale_colour_manual(values = my_12color_palette)+
  theme(  panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.title=element_blank(),
          panel.border = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face="bold"),
          plot.title = element_text(hjust = 0.5),
          axis.text = element_blank(),       
          axis.ticks = element_blank(), 
          panel.background = element_blank())
ggsave("umap_all.pdf",width = 14,height = 10)
