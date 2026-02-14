#加载
library(Seurat)
library(ggplot2)
library(tidydr)
library(harmony)
library(clustree)
library(patchwork)
# library(data.table)
library(stringr)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/4HARMONY")
getwd()

#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/3NORMALIZE/3pbmc_Normalize.rds")

#设置激活的矩阵及分组信息
table(Idents(pbmc))
Idents(pbmc) = "orig.ident"
table(Idents(pbmc))
# AA1   AA2  NOR1  NOR2 
# 11327  9244  5256  5458

#10个变化最大的基因
top10 <- head(VariableFeatures(pbmc), 10)

#画图
pdf(file="top10火山图.pdf",width=7,height=6) 
LabelPoints(plot = VariableFeaturePlot(object = pbmc), points = top10, repel = TRUE)
dev.off()

#PCA
pbmc <- RunPCA(pbmc, verbose = F)

#主成分分析图形
p <- DimPlot(pbmc, reduction = "pca", group.by = "orig.ident")+
  tidydr::theme_dr(xlength = 0.2, 
                   ylength = 0.2,
                   arrow = arrow(length = unit(0.1, "inches"),type = "closed",ends = 'last'))+ 
  theme(panel.grid = element_blank(),      
        axis.title = element_text(face = 2,hjust = 0.03))+ 
  labs(x = "PCA_1", y = "PCA_2",title = NULL)  
ggsave("PCA.pdf",p,width = 4.5, height = 3.35,dpi = 800) 


#绘制每个PCA成分的相关基因
pdf(file="PCA相关基因.pdf",width=10,height=9)
VizDimLoadings(object = pbmc, dims = 1:4, reduction = "pca",nfeatures = 20)
dev.off()

#主成分分析热图
pdf(file="主成分分析热图.pdf",width=10,height=9)  
DimHeatmap(object = pbmc, dims = 1:8, cells = 500, balanced = TRUE,nfeatures = 30,ncol=4)
dev.off()

#选取合适的PC
#主成分累积贡献大于90%,选择拐点
pdf(file="拐点.pdf",width=7,height=6)
ElbowPlot(pbmc, ndims = 50)   
dev.off()


#确定与每个 PC 的百分比 
pct <- pbmc [["pca"]]@stdev / sum( pbmc [["pca"]]@stdev) * 100
pct

#计算每个 PC 的累计百分比
cumu <- cumsum(pct) 
cumu
#保存
saveRDS(pbmc,"PCA.rds")

#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/4HARMONY/PCA.rds")

#设置PC
pcs = 1:13

#harmony
pbmc <- RunHarmony(pbmc, group.by.vars="orig.ident", assay.use="RNA", max.iter.harmony = 20)

table(pbmc@meta.data$orig.ident)
# AA1   AA2  NOR1  NOR2 
# 11327  9244  5256  5458 

#从0.1-2的resolution结果均运行一遍
seq = seq(0.1,2,by=0.1)
pbmc <- FindNeighbors(pbmc,  dims = pcs) 
for (res in seq){
  pbmc = FindClusters(pbmc, resolution = res)
}

#画图
p1 = clustree(pbmc,prefix = "RNA_snn_res.")+coord_flip()
p = p1+plot_layout(widths = c(3,1)) 
ggsave("RNA_sun_res.png", p, width = 30, height = 14)

#保存
saveRDS(pbmc,"pre5pbmc_UMPA.TSNE.rds")

#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/4HARMONY/pre5pbmc_UMPA.TSNE.rds")

#降维聚类(harmony)
pbmc <- FindNeighbors(pbmc, reduction = "harmony",  dims = pcs) %>% FindClusters(resolution = 0.3)
pbmc <- RunUMAP(pbmc, reduction = "harmony",  dims = pcs) %>% RunTSNE(dims = pcs, reduction = "harmony")

colnames(pbmc@meta.data)

#分组group：AA/NOR
group=str_split(colnames(pbmc@assays$RNA),'_',simplify = T)[,1] 
group=ifelse(str_detect(group,"AA"),"AA","NOR")  

#如果向量符合"AA"赋予group "AA"，否则赋予group"NOR".
table(group)
pbmc$group = group     
#查看前五个
pbmc$group[1:5]

#画图
Biocols = c("#5F9EA0","#a8cee0","#fad1e0","#d3bad9","#caeac2","#65c2a4","#7B68EE","#800080","#A0522D","#D2B48C","#D2691E","#fdd0a2","#89a6af","#1b79af","#DD6E57","#B2182B")

p <- DimPlot(pbmc, reduction = "umap", label = T,cols = Biocols)+
  tidydr::theme_dr(xlength = 0.2, 
                   ylength = 0.2,
                   arrow = arrow(length = unit(0.1, "inches"),type = "closed",ends = 'last'))+  #修改箭头，类型选择closed/open[Package grid version 4.3.1 Index]
  theme(panel.grid = element_blank(),      #去除面板背景
        axis.title = element_text(face = 2,hjust = 0.03))+  #face是坐标轴字体粗细,hjust是字体位置
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)   #修改x、y轴、标题名称
ggsave("UMAP总改.pdf",p,width = 8.2, height = 6,dpi = 800)

#保存
saveRDS(pbmc,"4HARMONY.rds")
####S2 B
#加载
library(dplyr)
library(scales)
library(ggalluvial)
library(scCustomize)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/5ANNOTATION")
getwd()

#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/4HARMONY/4HARMONY.rds")

DefaultAssay(pbmc)
# [1] "RNA"
table(Idents(pbmc))
# 0    1    2    3    4    5    6    7    8    9   10   11   12   13   14   15 
# 5863 4014 3675 3590 3131 3065 2156 1788  983  910  587  353  341  303  263  263 
##获取标识
Idents(pbmc) = "seurat_clusters"
#寻找marker
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE,logfc.threshold = 1,min.pct = 0.3) 
write.csv(pbmc.markers,file="seurat_cluster_markers10.3.RNA.csv")

#提取前10的marker
top10 <- pbmc.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC) 
View(top10)
write.csv(top10,"10.3seurat_cluster_top10.csv",row.names = T)
#对这些基因进行scaledata
markers = as.data.frame(top10[,"gene"]) 

pbmc <- ScaleData(pbmc, features = as.character(unique(markers$gene)))

#画图
p = DoHeatmap(pbmc,
              features = as.character(unique(markers$gene)),
              group.by = "seurat_clusters")
ggsave("Heatclus.pdf", p, width = 40, height = 27)

#每个细胞亚群抽最少的细胞类型
allCells = names(Idents(pbmc)) 
allType = levels(Idents(pbmc))
choose_Cells = unlist(lapply(allType, function(x){
  cgCells = allCells[Idents(pbmc)== x ]
  cg=sample(cgCells,min(table(pbmc@meta.data$seurat_clusters)))
  cg
})) 

#提取
cg_sce = pbmc[, allCells %in% choose_Cells] 
table(Idents(cg_sce))

#画图
p = DoHeatmap(cg_sce,
              features = as.character(unique(markers$gene)),
              group.by = "seurat_clusters")
ggsave("Heatclusmin.pdf", p, width = 30, height = 27)

#创建marker集合
marker_list <- 'NRXN1, SCN7A, SEMA3B, CADM1, CADM3, TPSB2, CPA3, CTSG, CD93, ACKR1, AQP1, TYRP1, PMEL, DCT, MLANA, CRABP1, CCL21, LYVE1, TFF3, TFPI, MMRN1, TAGLN, ACTA2, TPM2, MYL9, DCN, COL1A1, COL1A2, COL3A1, CFD, APOD, DCD, KRT19, AQP5, KRT7, SNORC, SCGB1B2P, SCGB1D2, SCGB2A2, CD68, CD1C, CLEC10A, LYZ, TYROBP, CD207, CXCL8, CD3D, CD3G, CD8A, PTPRC, GNLY, NKG7, FLG, LOR, KRT1, KRT10, S100A7, KRT6A, GJB6, KRT5, KRT14'
markers <- as.character(unlist(strsplit(marker_list,split=", ")))
width <- length(markers)*0.25+1
height <- length(levels(pbmc))*0.2+2
p <- DotPlot(pbmc, features = markers,) + RotatedAxis()+labs(x = NULL, y = NULL)+
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid"))+ ##加边框 [Package Seurat version 5.1.0 Index]
  theme(axis.text=element_text(size=8),axis.title.x=element_text(size=12),axis.title.y=element_text(size=12),legend.text=element_text(size=8),legend.title=element_text(size=8),legend.key.size=unit(0.13, "inches"))+
  scale_color_gradientn(values = seq(0, 1, 1/7), colours = c('#337AB7',"#4E99C7","#A7CFE4","#D1E5F0","#FCD5BF","#F09C7B","#DD6E57","#B2182B"))  # 应用自定义的颜色渐变
ggsave("total.pdf", p, width = 16, height = 6)