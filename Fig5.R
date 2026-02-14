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
p <- FeaturePlot_scCustom(seurat_object = pbmc, features = c("CXCL8","IL1B","IL6","PMEPA1"),num_columns = 2)
ggsave("纤维化相关FeaturePlot.pdf", p, width = 8, height = 6)

#提取D细胞
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/6SUBSET/D")
getwd()

levels(Idents(pbmc))
Idents(pbmc)="celltype.1"
pbmc.D=subset(pbmc,idents=c("DC and Mac"))
table(pbmc.D@meta.data$group)
# AA NOR 
# 472 511 
pbmc.D <- NormalizeData(pbmc.D, normalization.method = "LogNormalize", scale.factor = 10000)
pbmc.D <- FindVariableFeatures(pbmc.D, selection.method = "vst", nfeatures = 2000)
pbmc.D <- ScaleData(pbmc.D,vars.to.regress = c("S.Score", "G2M.Score"))
pbmc.D <- RunPCA(pbmc.D, verbose = F)
pdf(file="拐点.pdf",width=7,height=6)
ElbowPlot(pbmc.D, ndims = 50)
dev.off()
#保存
saveRDS(pbmc.D,"pbmc.D_dims.rds")

#读取
pbmc.D<- readRDS("pbmc.D_dims.rds")
#选取拐点为20个
seq = seq(0.1,2,by=0.1)
pbmc.D <- FindNeighbors(pbmc.D,  dims = 1:20) 
for (res in seq){
  pbmc.D = FindClusters(pbmc.D, resolution = res)
}

#画图
p1 = clustree(pbmc.D,prefix = "RNA_snn_res.")+coord_flip()
p = p1+plot_layout(widths = c(3,1)) #要控制不同地块的布局方式，需要添加布局规范。 如果是嵌套网格，布局的作用域是当前的嵌套级别。[Package patchwork version 1.2.0.9000 Index]
ggsave("RNA_sun_res.png", p, width = 30, height = 14)

saveRDS(pbmc.D,"pbmc.D_Neighbors.rds")
#读取
pbmc.D<- readRDS("pbmc.D_Neighbors.rds")
#选取分辨率为1。
pbmc.D <- FindNeighbors(pbmc.D, reduction = "harmony",  dims = 1:20) %>% FindClusters(resolution = 1)
pbmc.D <- RunUMAP(pbmc.D, reduction = "harmony",  dims = 1:20) %>% RunTSNE(dims = 1:20, reduction = "harmony")

saveRDS(pbmc.D,"pbmc.D_umap.rds")

pbmc.D$celltype.1 <- recode(pbmc.D@meta.data$seurat_clusters,
                            "0" = "LC",  #0与5均表达CD207,CD1A,EPCAM,考虑朗格汉斯细胞可能大
                            "1" = "cDC2",  #高表达CD1C, FCER1A, HLA-DQA1
                            "2" = "cDC1",  #高表达CLEC9A, FLT3, IDO1
                            "3" = "Macro",#mono?macs?  APOE高,考虑macs可能性大
                            "4" = "Macro", 
                            "5" = "LC",   #热图中和0高度相似
                            "6" = "Macro_IL1B",  #热图中167相似，M1巨噬细胞？巨噬细胞与cDC临界？IL3R高，包含部分pDC？
                            "7" = "cDC2",  #高表达CD1C, FCER1A, HLA-DQA1
                            "8" = "Macro", 
                            "9" = "Macro")
Idents(pbmc.D)="celltype.1"
Biocols = c("#a8cee0","#fad1e0","#fdd0a2","#98FB98","#DD6E57","#65c2a4","#d3bad9","#89a6af","#1b79af","#B2182B")
p = DimPlot(pbmc.D, reduction = "umap", label = T, label.box = F, cols = Biocols)+ 
  tidydr::theme_dr(xlength = 0.2, 
                   ylength = 0.2,
                   arrow = arrow(length = unit(0.1, "inches"),type = "closed",ends = 'last'))+  #修改箭头，类型选择closed/open[Package grid version 4.3.1 Index]
  theme(panel.grid = element_blank(),      #去除面板背景
        axis.title = element_text(face = 2,hjust = 0.03))+  #face是坐标轴字体粗细,hjust是字体位置
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)   #修改x、y轴、标题名称
ggsave("c_umap.pdf",p,width = 8, height = 6,dpi = 800)
saveRDS(pbmc.D,"pbmc.D.rds")#1:20 1

p <- FeaturePlot_scCustom(seurat_object = pbmc.D, features = c("CXCL8","IL1B"),split.by = "orig.ident", num_columns = 4)
ggsave("CXCL8IL1B.pdf", p, width = 16, height = 6)

#将DC分类放进去
library(clustree)
library(patchwork)
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/5ANNOTATION/5ANNOTATION.rds")
sco = readRDS("/home/lianyi/WFsxhxj/AANOR12/6SUBSET/D/pbmc.D.rds")

pbmc$First_clusters <- pbmc$celltype.1
levels(pbmc$celltype.1)
# 保存二次分群结果
sco$Second_clusters <- sco$celltype.1 

# 初始化一个占位符列（例如填充 NA）
pbmc$Combined_clusters <- NA

# 将二次分群的子群信息合并到原始对象中
cells_in_subset <- colnames(sco)
pbmc$Combined_clusters[cells_in_subset] <- sco$Second_clusters

pbmc$Combined_clusters <- recode(pbmc@meta.data$Combined_clusters,
                                 "1" = "LC",  
                                 "2" = "cDC2",  
                                 "3" = "cDC1",  
                                 "4" = "Macro",
                                 "5" = "Macro_IL1B")


# 对于未被二次分群的细胞，保留初次分群结果
pbmc$Combined_clusters[is.na(pbmc$Combined_clusters)] <- 
  pbmc$First_clusters[is.na(pbmc$Combined_clusters)]

pbmc$Combined_clusters <- recode(pbmc@meta.data$Combined_clusters,
                                 "1" = "Endothelial",  
                                 "2" = "Pericytes and vSMC", 
                                 "3" = "Fibroblast", 
                                 "4" = "Keratinocyte", 
                                 "5" = "T and NK",
                                 "7" = "Melanocyte", 
                                 "8" = "Secretory cell", 
                                 "9" = "Mast", 
                                 "10" = "Neurocyte")



DimPlot(pbmc, group.by = "Combined_clusters", label = TRUE)
saveRDS(pbmc,"pbmc.Combined.D.rds")

pbmc <- pbmc[,pbmc@meta.data$group %in% 'AA']
# pbmc <- pbmc[,pbmc@meta.data$group %in% 'NOR']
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

#画图
#总
groupSize <- as.numeric(table(cellchat@idents))
pdf("4NetVisual_overview_all.pdf", width = 8, height = 6)
par(xpd = TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, 
                 label.edge= F, title.name = "Interaction weights/strength")
dev.off()

#分开
pdf("5NetVisual_overview_split.pdf", width = 6, height = 5)
mat <- cellchat@net$weight
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  par(xpd = TRUE)
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, 
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

#按信号通路
mypathways <- cellchat@netP$pathways
mypathways <- mypathways[c(1,2,4,6,9,12,15,17,23,32,34,36,41,51,58,59,63,64,65,73,74,79,80,83,85,92,96,100,106,107,109)]
mypathways

#信号通路
pdf("6NetVisual_pathways_circle.pdf", width = 6, height = 5)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  netVisual_aggregate(cellchat,signaling = pathways.show,layout = "circle")
}
dev.off()

#和弦图
pdf("7NetVisual_pathways_chord.pdf", width = 10, height = 8)
for(pathways.show in mypathways){
  netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord")
}
dev.off()

#热图
pdf("8NetVisual_pathways_heatmap.pdf", width = 10, height = 7)
for(pathways.show in mypathways){
  par(xpd = TRUE)
  p <- netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
  plot(p)
}
dev.off()

#信号通路内的配体-受体
dir.create("9Pathways")
for(pathways.show in mypathways){
  pdf(paste0("9Pathways/", pathways.show, ".pdf"), width = 8, height = 6.5)
  # 配体-受体贡献度展示
  netAnalysis_contribution(cellchat, signaling = pathways.show)
  pairLR <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)$interaction_name
  for(LR.show in pairLR){
    # 网络图展示细胞间的配体-受体互作
    netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "circle")
  }
  for(LR.show in pairLR){
    # 和弦图展示细胞间的配体-受体互作
    netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
  }
  dev.off()
}

levels(cellchat@idents)

#显示所有的细胞间配体-受体互作
p <- netVisual_bubble(cellchat, sources.use = 1:length(levels(cellchat@idents)), 
                      targets.use = 1:length(levels(cellchat@idents)), remove.isolate = FALSE)
ggsave("10CCI_all.pdf", p, width = 20, height = 60, limitsize = F)

#指定细胞间的配体-受体互作
p <- netVisual_bubble(cellchat, sources.use = c(8), targets.use = c(3,4,5,6,9,12,14), remove.isolate = FALSE)
ggsave("11CCI_subcell.pdf", p, width = 8, height = 40, limitsize = F)

#指定细胞和信号通路的配体-受体互作
p <- netVisual_bubble(cellchat, sources.use = 8, targets.use = c(3,4,5,6,9,12,14), signaling = "CXCL", remove.isolate = FALSE)
ggsave("12CCI_subcell_subpathway.pdf", p, width = 8, height = 6, limitsize = F)

#指定细胞和信号通路的配体-受体互作
pairLR.use <- c("CXCL8_CXCR2","CXCL8_ACKR1","CXCL2_CXCR2","CXCL2_ACKR1","CXCL12_CXCR4")
pairLR.use <- data.frame(interaction_name = pairLR.use)
p <- netVisual_bubble(cellchat, sources.use = 8, targets.use = c(3,4,5,6,9,12,14), pairLR.use =  pairLR.use, remove.isolate = FALSE)
ggsave("13CCI_subcell_subLR.pdf", p, width = 8, height = 6, limitsize = F)

#配体、受体基因表达
p <- plotGeneExpression(cellchat, signaling = "CXCL")
ggsave("14GeneExpression_violin_sig.pdf", p, width = 10, height = 9, limitsize = F)
p <- plotGeneExpression(cellchat, signaling = "CXCL", enriched.only = FALSE)
ggsave("15GeneExpression_violin_all.pdf", p, width = 10, height = 9, limitsize = F)

#细胞通信网络系统分析
#计算每个细胞组的多个网络中心测量
#随时识别细胞间通信网络中占主导地位的发送者、接收者、调解者和影响者。
cellchat2 <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
pdf("16SignalingRole.pdf", width = 6, height = 4.5)
for(pathways.show in mypathways){
  netAnalysis_signalingRole_network(cellchat2,signaling=pathways.show,
                                    width=8,height=2.5,font.size=10)
}
dev.off()

#分别读取
AA <-readRDS("~/WFsxhxj/AANOR12/10Cellchat/AA(MACRO_IL1B)/3cellchat.rds")
NOR <- readRDS("~/WFsxhxj/AANOR12/10Cellchat/NOR((MACRO_IL1B)/3cellchat.rds")
cellchat.list <- list(NOR = NOR, AA = AA)
cellchat.merged <- mergeCellChat(cellchat.list, add.names = names(cellchat.list))
# 通用参数设置
comparison <- c(2,1)       

p<- netVisual_bubble( 
  signaling = c("CXCL","IL1"),
  cellchat.merged, 
  sources.use = 8,         # 指定分泌细胞类型索引
  targets.use = c(3,4,5,6,8,9,12,14),    # 指定接收细胞类型索引
  comparison = comparison, 
  angle.x = 45,            # X轴标签旋转角度
  title.name = "L-R Interaction Strength Comparison",
  max.dataset = c(1,2),         # 根据疾病组最大强度归一化颜色
  remove.isolate = FALSE)
ggsave("CXCL.IL1对比.pdf", p, width = 7, height = 4, limitsize = F)