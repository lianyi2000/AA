#加载
library(Seurat)
library(ggplot2)
library(dplyr)
library(scales)
library(tidydr)
library(ggalluvial)
library(scCustomize)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/5ANNOTATION/FeaturePlot")
getwd()
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/5ANNOTATION/5ANNOTATION.rds")
p <- FeaturePlot_scCustom(seurat_object = pbmc, features = c('IFNG','TNF','IL2','IL4',"IL5","IL13","IL17A","IL17F","IL22"),num_columns = 3)
ggsave("TH相关FeaturePlot.pdf", p, width = 12, height = 9)


#加载
library(clustree)
library(patchwork)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/6SUBSET/T")
getwd()

levels(Idents(pbmc))
Idents(pbmc)="celltype.1"
pbmc.T=subset(pbmc,idents=c("T and NK"))
table(pbmc.T@meta.data$group)
# AA  NOR 
# 1592 1473 
pbmc.T <- NormalizeData(pbmc.T, normalization.method = "LogNormalize", scale.factor = 10000)
pbmc.T <- FindVariableFeatures(pbmc.T, selection.method = "vst", nfeatures = 2000)
pbmc.T <- ScaleData(pbmc.T,vars.to.regress = c("S.Score", "G2M.Score"))
pbmc.T <- RunPCA(pbmc.T, verbose = F)
pdf(file="拐点.pdf",width=7,height=6)
ElbowPlot(pbmc.T, ndims = 50)
dev.off()
#保存
saveRDS(pbmc.T,"pbmc.T_dims.rds")

#读取（分拐点）
pbmc.T<- readRDS("pbmc.T_dims.rds")
#15个
seq = seq(0.1,2,by=0.1)
pbmc.T <- FindNeighbors(pbmc.T,  dims = 1:15) 
for (res in seq){
  pbmc.T = FindClusters(pbmc.T, resolution = res)
}

#画图
p1 = clustree(pbmc.T,prefix = "RNA_snn_res.")+coord_flip()
p = p1+plot_layout(widths = c(3,1))
ggsave("RNA_sun_res.png", p, width = 30, height = 14)

#读取(分分辨率)
pbmc.T = readRDS("pbmc.T_Neighbors.rds")

#保存
saveRDS(pbmc.T,"pbmc.T_Neighbors.rds")

pbmc.T <- FindNeighbors(pbmc.T, reduction = "pca",  dims = 1:15
) %>% FindClusters(resolution = 0.1)

pbmc.T <- RunUMAP(pbmc.T, reduction = "pca",  dims = 1:15) %>% RunTSNE(dims = 1:15, reduction = "pca")
saveRDS(pbmc.T,"pbmc.T_umap.rds")
#读取
pbmc.T = readRDS("pbmc.T_umap.rds")

pbmc.T$celltype <- recode(pbmc.T@meta.data$seurat_clusters,
                          "0" = "Th",
                          "1" = "Th",
                          "2" = "Treg",
                          "3" = "CD8 T",
                          "4" = "Th",
                          "5" = "NK")
Idents(pbmc.T)="celltype"  
Biocols = c("#a8cee0","#fad1e0","#fdd0a2","#98FB98","#65c2a4","#d3bad9","#89a6af","#1b79af","#B2182B")
p = DimPlot(pbmc.T, reduction = "umap", label = T, label.box = F, cols = Biocols)+ 
  tidydr::theme_dr(xlength = 0.2, 
                   ylength = 0.2,
                   arrow = arrow(length = unit(0.1, "inches"),type = "closed",ends = 'last'))+  
  theme(panel.grid = element_blank(),      
        axis.title = element_text(face = 2,hjust = 0.03))+  
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)  
ggsave("c_umap.pdf",p,width = 8, height = 6,dpi = 800)

p <- FeaturePlot_scCustom(seurat_object = pbmc.T, features = c('IFNG','TNF','IL2',"IL13","IL23A"),num_columns = 4,split.by = "orig.ident")
ggsave("差异TH相关FeaturePlot.pdf", p, width = 20, height = 20)

saveRDS(pbmc.T,"pbmc.T.rds")#pca1:15 0.1

#将T分类放进去
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/5ANNOTATION/5ANNOTATION.rds")
sco = readRDS("/home/lianyi/WFsxhxj/AANOR12/6SUBSET/T/pbmc.T.rds")

pbmc$First_clusters <- pbmc$celltype.1
levels(pbmc$celltype.1)
# 保存二次分群结果
sco$Second_clusters <- sco$celltype 

# 初始化一个占位符列（例如填充 NA）
pbmc$Combined_clusters <- NA

# 将二次分群的子群信息合并到原始对象中
cells_in_subset <- colnames(sco)
pbmc$Combined_clusters[cells_in_subset] <- sco$Second_clusters

pbmc$Combined_clusters <- recode(pbmc@meta.data$Combined_clusters,
                                 "1" = "Th",  
                                 "2" = "Treg",  
                                 "3" = "CD8 T",  
                                 "4" = "NK")


# 对于未被二次分群的细胞，保留初次分群结果
pbmc$Combined_clusters[is.na(pbmc$Combined_clusters)] <- 
  pbmc$First_clusters[is.na(pbmc$Combined_clusters)]

pbmc$Combined_clusters <- recode(pbmc@meta.data$Combined_clusters,
                                 "1" = "Endothelial",  
                                 "2" = "Pericytes and vSMC", 
                                 "3" = "Fibroblast", 
                                 "4" = "Keratinocyte", 
                                 "6" = "DC and Mac",
                                 "7" = "Melanocyte", 
                                 "8" = "Secretory cell", 
                                 "9" = "Mast", 
                                 "10" = "Neurocyte")



DimPlot(pbmc, group.by = "Combined_clusters", label = TRUE)
saveRDS(pbmc,"pbmc.Combined.T.rds")

#加载
library(data.table)
library(stringr)
library(tibble)
library(DoubletFinder)
library(Rogue)
library(harmony)
library(SingleR)
library(tidyverse)
library(CellChat)

#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/10Cellchat")
getwd()
#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/10Cellchat/pbmc.Combined.T.rds")
pbmc <- pbmc[,pbmc@meta.data$group %in% 'AA']
#pbmc <- pbmc[,pbmc@meta.data$group %in% 'NOR']
#创建CellChat对象
table(pbmc@meta.data$orig.ident)
table(pbmc@meta.data$celltype.1)
table(pbmc@meta.data$Combined_clusters)
matrix1 = as.matrix(GetAssayData(object = pbmc@assays$RNA, layer = "data"))

cellchat <- createCellChat(matrix1,meta=pbmc@meta.data,
                           group.by="celltype.1")
cellchat <- createCellChat(matrix1,meta=pbmc@meta.data,
                           group.by="Combined_clusters")
#设置配体受体交互数据库,小鼠用CellChatDB.mouse
CellChatDB <- CellChatDB.human

#自分泌/旁分泌信号相互作用
#细胞外基质（ECM）受体相互作用
#细胞-细胞接触相互作用
showDatabaseCategory(CellChatDB)

#添加参考数据库
#可以选择数据库子集用于分析
cellchat@DB
#CellChatDB <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB

#提取细胞通讯信号基因
cellchat <- subsetData(cellchat)

#多线程
future::plan("multisession", workers = 16)

#识别过表达的配体、受体基因
cellchat <- identifyOverExpressedGenes(cellchat)

#识别过表达的配体-受体对
cellchat <- identifyOverExpressedInteractions(cellchat)

#数据校正（可选）
#根据高度可信的实验验证的PPI网络中定义的基因表达值来平滑基因的表达值
cellchat <- projectData(cellchat, PPI.human)

#计算通信概率并推断cellchat网络,如果用非校正数据，raw.use = T
cellchat <- computeCommunProb(cellchat, raw.use = F) 
cellchat <- filterCommunication(cellchat, min.cells = 10)

#在信号通路级别推断细胞-细胞通信
cellchat <- computeCommunProbPathway(cellchat)

#提取细胞互作结果
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "1Gene.csv", row.names = F)

#信号通路级别
df.netP <- subsetCommunication(cellchat, slot.name = "netP")
write.csv(df.netP, "2Pathway.csv", row.names = F)

#计算整合的细胞通信网络
cellchat <- aggregateNet(cellchat)

#保存结果
saveRDS(cellchat, file = "3cellchat.rds")

AA <-readRDS("~/WFsxhxj/AANOR12/10Cellchat/AA（T分类后)/3cellchat.rds")
NOR <- readRDS("~/WFsxhxj/AANOR12/10Cellchat/NOR(T分类后)/3cellchat.rds")

cellchat.list <- list(NOR = NOR, AA = AA)
cellchat.merged <- mergeCellChat(cellchat.list, add.names = names(cellchat.list))
levels(cellchat.merged@idents[["AA"]])
# [1] "CD8 T"              "DC and Mac"         "Endothelial"       
# [4] "Fibroblast"         "Keratinocyte"       "Mast"              
# [7] "Melanocyte"         "Neurocyte"          "NK"                
# [10] "Pericytes and vSMC" "Secretory cell"     "Th"                
# [13] "Treg"    
# 通用参数设置
comparison <- c(2,1)       # 对比第1组(Control)和第2组(Disease)

p<- netVisual_bubble( 
  signaling = c("IL2","TNF","IFN-II","IL4"),
  cellchat.merged, 
  sources.use = c(9,12),         # 指定分泌细胞类型索引
  targets.use = c(1,2,4,5,9,12,13),    # 指定接收细胞类型索引
  comparison = comparison, 
  angle.x = 45,            # X轴标签旋转角度
  title.name = "L-R Interaction Strength Comparison",
  max.dataset = c(1,2),          # 根据疾病组最大强度归一化颜色
  remove.isolate = FALSE)
ggsave("细胞因子对比.pdf", p, width = 7, height = 5, limitsize = F)