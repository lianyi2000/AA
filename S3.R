#加载
library(Seurat)
library(ggplot2)
library(clustree)
library(patchwork)
library(dplyr)
library(ggalluvial)
library(tidydr)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/6SUBSET/T")
getwd()
#读取
pbmc.T = readRDS("pbmc.T.rds")
Idents(pbmc.T)="celltype"  
Biocols = c("#a8cee0","#fad1e0","#fdd0a2","#98FB98","#65c2a4","#d3bad9","#89a6af","#1b79af","#B2182B")
p = DimPlot(pbmc.T, reduction = "umap", cols = Biocols, split.by = "group")+
  # NoLegend()+  #去除图例注释（颜色对应含义）
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)+   
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank(),axis.title = element_text(face = 2))+   
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid")) 
ggsave("g_umap.pdf",p,width = 10, height = 4,dpi = 800)

#结构图
##堆叠柱状图(group.s.cluster AA/NOR)
color_cluster=c("#a8cee0","#fad1e0","#fdd0a2","#98FB98")
names(color_cluster)=c()
show_col(color_cluster)
Idents(pbmc.T)<-"celltype"
table(Idents(pbmc.T),pbmc.T$group)
Cellratio <- prop.table(table(Idents(pbmc.T),pbmc.T$group),margin=2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio)<-c("celltype","sample","ratio")
p<-ggplot(Cellratio,aes(x=sample,y=ratio,fill=celltype,stratum=celltype,alluvium=celltype))+
  geom_col(width=0.4,color=NA)+
  geom_flow(width=0.4,alpha=0.2,knot.pos=0)+
  scale_fill_manual(values=color_cluster)+
  theme_classic()+
  theme(panel.border=element_rect(fill=NA,color="black",size=0.5,linetype="solid"))
# theme(legend.position='none')#取消图例展示
ggsave(plot=p,"group.sc.pdf",width=10,height=8)

#重新进行点图注释
Idents(pbmc.T)="celltype"
marker_list <- 'CD3D, CD3E, IL7R, CXCR4, CD8A, CD8B, IFNG, CCL5, GZMA, NKG7, XCL2, XCL1, AREG, TRDC, FOXP3, IL2RA, CTLA4, TNFRSF4, GATA3, IL17RB, IL13, IL5, MKI67, STMN1'
markers <- as.character(unlist(strsplit(marker_list,split=", ")))
width <- length(markers)*0.25+1
height <- length(levels(pbmc.T))*0.2+2
p <- DotPlot(pbmc.T, features = markers,) + RotatedAxis()+labs(x = NULL, y = NULL)+
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid"))+ 
  theme(axis.text=element_text(size=8),axis.title.x=element_text(size=12),axis.title.y=element_text(size=12),legend.text=element_text(size=8),legend.title=element_text(size=8),legend.key.size=unit(0.13, "inches"))+
  scale_color_gradientn(values = seq(0, 1, 1/7), colours = c('#337AB7',"#4E99C7","#A7CFE4","#D1E5F0","#FCD5BF","#F09C7B","#DD6E57","#B2182B")) 
ggsave("注释后总.pdf", p, width = 16, height = 6)

#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/6SUBSET/D")
getwd()
#读取
pbmc.D = readRDS("pbmc.D.rds")

Idents(pbmc.D)="celltype.1"  #注释细致点
Biocols = c("#a8cee0","#fad1e0","#fdd0a2","#98FB98","#DD6E57","#65c2a4","#d3bad9","#89a6af","#1b79af","#B2182B")
p = DimPlot(pbmc.D, reduction = "umap", cols = Biocols, split.by = "group")+
  # NoLegend()+  #去除图例注释（颜色对应含义）
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)+  
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank(),axis.title = element_text(face = 2))+  
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid"))
ggsave("g_umap.pdf",p,width = 10, height = 4,dpi = 800)

#group
color_cluster=c('#337AB7',"#4E99C7","#87CEFA","#40E0D0","#00FF00","#7FFFAA","#FFFF00","#FFD700","#A7CFE4","#D1E5F0","#DCDCDC","#FCD5BF","#F09C7B","#DD6E57","#FF0000","#B2182B")
Idents(pbmc.D)<-"celltype.1"
table(Idents(pbmc.D),pbmc.D$group)
Cellratio <- prop.table(table(Idents(pbmc.D),pbmc.D$group),margin=2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio)<-c("celltype","sample","ratio")
p<-ggplot(Cellratio,aes(x=sample,y=ratio,fill=celltype,stratum=celltype,alluvium=celltype))+
  geom_col(width=0.4,color=NA)+
  geom_flow(width=0.4,alpha=0.2,knot.pos=0)+#knot.pos参数可以使连线变直
  scale_fill_manual(values=color_cluster)+
  theme_classic()+
  theme(panel.border=element_rect(fill=NA,color="black",size=0.5,linetype="solid"))
# theme(legend.position='none')#取消图例展示
ggsave(plot=p,"group.cell1.pdf",width=10,height=8)

#重新进行点图注释
Idents(pbmc.D)="celltype.1"
marker_list <- c("IL1B, CXCL8, G0S2, RNASE1, C1QC, C1QA, CLEC9A, FLT3, IDO1, CD1C, CCR2, CLEC10A, CD207, CD1A, EPCAM")
markers <- as.character(unlist(strsplit(marker_list,split=", ")))
width <- length(markers)*0.25+1
height <- length(levels(pbmc.D))*0.2+2
p <- DotPlot(pbmc.D, features = markers,) + RotatedAxis()+labs(x = NULL, y = NULL)+
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid"))+ ##加边框 [Package Seurat version 5.1.0 Index]
  theme(axis.text=element_text(size=8),axis.title.x=element_text(size=12),axis.title.y=element_text(size=12),legend.text=element_text(size=8),legend.title=element_text(size=8),legend.key.size=unit(0.13, "inches"))+
  scale_color_gradientn(values = seq(0, 1, 1/7), colours = c('#337AB7',"#4E99C7","#A7CFE4","#D1E5F0","#FCD5BF","#F09C7B","#DD6E57","#B2182B"))  # 应用自定义的颜色渐变
ggsave("注释后总.pdf", p, width = 16, height = 6)