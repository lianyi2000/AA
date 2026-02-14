####S1####
library(Seurat) 
library(ggplot2)
library(patchwork)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12")
getwd()

##获取matrix.mtx、genes.tsv和barcodes.tsv##
samples <- list.files("AANOR12")  

# 创建一个空的列表
seurat_list <- list() 

#读取数据并创建Seurat对象
#删除，小于200个基因表达的细胞，小于3个细胞表达的基因
for (sample in samples) {
  #文件路径
  data.path <- paste0("AANOR12/", sample) 
  
  #读取10x数据,strip.suffix = TRUE去除所有细胞barcode后的"_1/2/3/.."
  seurat_data <- Read10X(data.dir = data.path) 
  
  #创建Seurat对象
  seurat_obj <- CreateSeuratObject(counts = seurat_data,project = sample,min.features = 200,min.cells = 3) 
  
  #添加到列表中
  seurat_list <- append(seurat_list, seurat_obj) 
}

##1.1先合并再过滤
#合并
seurat_combined <- merge(seurat_list[[1]], 
                         y = seurat_list[-1],
                         add.cell.ids = samples)  

#将Layers融合
pbmc = JoinLayers(seurat_combined) 

#查看
table(pbmc@meta.data$orig.ident) #[Package base version 4.3.1 Index]

#质量控制
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/1QC")
getwd()


#线粒体基因比例
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-") 

#红细胞比例
HB.genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
HB.genes <- CaseMatch(HB.genes, rownames(pbmc)) 
pbmc[["percent.HB"]]<-PercentageFeatureSet(pbmc, features=HB.genes) 

#查看count/frature/hb/mt间相关性
FeatureScatter(pbmc, "nCount_RNA", "percent.mt", group.by = "orig.ident") 
FeatureScatter(pbmc, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident")
FeatureScatter(pbmc, "nFeature_RNA", "percent.mt", group.by = "orig.ident")
FeatureScatter(pbmc, "nCount_RNA", "percent.HB", group.by = "orig.ident")
FeatureScatter(pbmc, "percent.mt", "percent.HB", group.by = "orig.ident")

#查看质控指标
#设置绘图元素
theme.set2 = theme(axis.title.x=element_blank(),text = element_text(size = 14))
plot.featrures = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB")
group = "orig.ident"

#质控前小提琴图
plots = list()
for(i in c(1:length(plot.featrures))){
  plots[[i]] = VlnPlot(pbmc, group.by=group, pt.size = 0,   
                       features = plot.featrures[i]) + theme.set2 + NoLegend()}
violin <- wrap_plots(plots = plots, nrow=2)  
violin
ggsave("before_qc.pdf", violin, width = 8, height = 6,dpi = 1200)

#设置质控指标
quantile(pbmc$nFeature_RNA, seq(0, 0.01, 0.001))
quantile(pbmc$nFeature_RNA, seq(0, 0.1, 0.01))
quantile(pbmc$nFeature_RNA, seq(0.9, 1, 0.01))
quantile(pbmc$nFeature_RNA, seq(0.99, 1, 0.001))
#plots[[1]] + geom_hline(yintercept = 500) + geom_hline(yintercept = 4500)
quantile(pbmc$nCount_RNA, seq(0.0, 0.1, 0.01))
quantile(pbmc$nCount_RNA, seq(0.9, 1, 0.01))
#plots[[2]] + geom_hline(yintercept = 22000)
quantile(pbmc$percent.mt, seq(0.9, 1, 0.01))
#plots[[3]] + geom_hline(yintercept = 20)
quantile(pbmc$percent.HB, seq(0.9, 1, 0.01))
#plots[[4]] + geom_hline(yintercept = 1)

#设置质控标准
#基因
minGene=300
maxGene=6500
#counts
minUMI=500
maxUMI=30000
#线粒体
pctMT=25
#血细胞
pctHB=0.2

#数据质控并绘制小提琴图
pbmc <- subset(pbmc, subset = nFeature_RNA > minGene & nFeature_RNA < maxGene &
                 nCount_RNA > minUMI  & nCount_RNA < maxUMI & percent.mt < pctMT & percent.HB < pctHB)#提取Seurat对象[Package SeuratObject version 5.0.2 Index]
plots = list()
for(i in seq_along(plot.featrures)){
  plots[[i]] = VlnPlot(pbmc, group.by=group, pt.size = 0,
                       features = plot.featrures[i]) + theme.set2 + NoLegend()}
violin <- wrap_plots(plots = plots, nrow=2)    
violin
ggsave("after_qc.pdf", plot = violin, width = 8, height = 6,dpi = 1200) 
dim(pbmc)
table(pbmc[[]]$orig.ident)
# AA1   AA2  NOR1  NOR2 
# 11843 10018  5693  5856

#查看count/frature/hb/mt间相关性
p <- FeatureScatter(pbmc, "nCount_RNA", "percent.mt", group.by = "orig.ident")
ggsave("nCount_mt.pdf",p, width = 8, height = 6,dpi = 1200) 
p <- FeatureScatter(pbmc, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident")
ggsave("nCount_nFeature.pdf",p, width = 8, height = 6,dpi = 1200) 
#保存
saveRDS(pbmc,"1pbmc_qc.rds") 

library(DoubletFinder)
library(dplyr)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/2DOUBLE.CELLCYCLE")
getwd()

#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/1QC/1pbmc_qc.rds")


#数据标准化、寻找可变特征、数据缩放
pbmc = pbmc %>%
  NormalizeData() %>%           
  FindVariableFeatures() %>%   
  ScaleData()                  

#PCA、UMAP、寻找邻居、聚类
pbmc = pbmc %>% 
  RunPCA() %>%                    
  RunUMAP(dims = 1:30) %>%        
  RunTSNE(dims = 1:30) %>%       
  FindNeighbors(dims = 1:30) %>%  
  FindClusters(resolution = 0.1) 
#首先获得最佳的pK值
#pK表示领域大小
sweep.res.list <- paramSweep(pbmc, PCs = 1:30, sct = FALSE) 
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE) 
bcmvn <- find.pK(sweep.stats) 
pk_best = bcmvn %>% 
  dplyr::arrange(desc(BCmetric)) %>%  
  dplyr::pull(pK) %>% 
  .[1] %>% as.character() %>% as.numeric()  

#然后估算出双细胞群中，homotypic doublets的比例
annotations <- pbmc$seurat_clusters
homotypic.prop <- modelHomotypic(annotations) 
print(homotypic.prop)

#双细胞占比为7.5%左右
nExp_poi <- round(0.075*nrow(pbmc@meta.data))  
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop)) 

# 模拟出的artificial doublet数量。不同取值对识别结果影响不大，默认为0.25
pbmc <- doubletFinder(pbmc, PCs = 1:30, 
                      pN = 0.25, pK = pk_best, nExp = nExp_poi.adj, 
                      reuse.pANN = FALSE, sct = FALSE)

#将列名改为"Double_score"和"Is_Double"
colnames(pbmc@meta.data)  

colnames(pbmc@meta.data)[length(colnames(pbmc@meta.data))-1] <- "Double_score" 
colnames(pbmc@meta.data)[length(colnames(pbmc@meta.data))] <- "Is_Double"

#查看DoubletFinder分析结果
head(pbmc@meta.data[, c("Double_score", "Is_Double")]) 

#绘制DoubletFinder分类的umap/tsne图
p <- DimPlot(pbmc, reduction = "umap", group.by = "Is_Double")+
  # NoLegend()+  
  labs(x = "UMAP1", y = "UMAP2",title = NULL)+  
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank())+   
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid")) 
ggsave("Douumap.pdf",p,width = 6, height = 4,dpi = 1200)

p <- DimPlot(pbmc, reduction = "tsne", group.by = "Is_Double")+
  # NoLegend()+ 
  labs(x = "TSNE1", y = "TSNE2",title = NULL)+  
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank())+   
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid")) 
ggsave("Doutsne.pdf",p,width = 6, height = 4,dpi = 1200)


plots = list()  
plot.featrures = c("nCount_RNA", "nFeature_RNA")
for(i in c(1:length(plot.featrures))){
  plots[[i]] = VlnPlot(pbmc, group.by="Is_Double", pt.size = 0,   
                       features = plot.featrures[i]) + theme(axis.title.x=element_blank()) + NoLegend()}
p <- wrap_plots(plots = plots, ncol = 2)
ggsave("violin.pdf", p, width = 8, height = 4,dpi = 1200) 
#过滤非单细胞数据
pbmc <- subset(pbmc, Is_Double == "Singlet")
table(pbmc@meta.data$orig.ident)
# AA1   AA2  NOR1  NOR2 
# 11327  9244  5256  5458 
#保存
saveRDS(pbmc,"2pbmc_double.rds")


##细胞周期评分
pbmc <- NormalizeData(pbmc)
#在单细胞周期分析时，通常只需要考虑三个阶段：G1、S、G2M（G2和M当做一个阶段)。"cc.genes"为Seurat包自带的数据集，储存了细胞周期的marker基因："s.genes"和"g2m.genes"，在对细胞周期阶段进行评分时，除了这两类外，剩下的归为g1.genes。
#获取G2M期相关基因
g2m_genes <- cc.genes$g2m.genes  #54个
g2m_genes <- CaseMatch(search=g2m_genes, match=rownames(pbmc))  

#获取S期相关基因
s_genes <- cc.genes$s.genes    #43个
s_genes <- CaseMatch(search=s_genes, match=rownames(pbmc)) 

#细胞周期阶段评分
pbmc <- CellCycleScoring(pbmc, g2m.features=g2m_genes, s.features=s_genes)#[Package Seurat version 5.1.0 Index]

colnames(pbmc@meta.data)#"S.Score"  "G2M.Score" "Phase"  
table(pbmc$Phase)
# G1   G2M     S 
# 14570  7251  9464 
#画图
p <- DimPlot(pbmc, reduction = "umap", group.by = "Phase")+
  # NoLegend()+  
  labs(x = "UMAP1", y = "UMAP2",title = NULL)+   
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank())+   
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid")) 
ggsave("Cycleumap.pdf",p,width = 6, height = 4,dpi = 1200)

p <- DimPlot(pbmc, reduction = "tsne", group.by = "Phase")+
  # NoLegend()+  
  labs(x = "TSNE1", y = "TSNE2",title = NULL)+  
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank())+   
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid")) 
ggsave("Cycletsne.pdf",p,width = 6, height = 4,dpi = 1200)

#保存
saveRDS(pbmc,"2pbmc_CellCycle.rds")

#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/3NORMALIZE")
getwd()

#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/2DOUBLE.CELLCYCLE/2pbmc_CellCycle.rds")

pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)

# 寻找2000个高变基因
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000) 

#可视化Identify the 15 most highly variable genes
top15 <- head(VariableFeatures(pbmc), 15)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(pbmc) 
plot2 <- LabelPoints(plot = plot1, points = top15, repel = TRUE) 
ggsave("top15gene2000.pdf", plot2, width = 10, height = 9,dpi = 1200)

# 结果存储在pbmc@assays$RNA@layers$scale.data
pbmc <- ScaleData(pbmc,vars.to.regress = c("S.Score", "G2M.Score")) #[Package Seurat version 5.1.0 Index]
##保存
saveRDS(pbmc,"3pbmc_Normalize.rds")
####S2####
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
####Fig1####
#初步注释
##AANOR12
pbmc$celltype.1 <- recode(pbmc@meta.data$seurat_clusters,
                          "0" = "Endothelial",
                          "1" = "Endothelial",
                          "2" = "Pericytes and vSMC",
                          "3" = "Fibroblast",
                          "4" = "Keratinocyte",
                          "5" = "T and NK",
                          "6" = "Keratinocyte", 
                          "7" = "Keratinocyte",
                          "8" = "DC and Mac",
                          "9" = "Keratinocyte",
                          "10" = "Melanocyte",
                          "11" = "Secretory cell",  
                          "12" = "Mast",
                          "13" = "Pericytes and vSMC",
                          "14" = "Neurocyte",   
                          "15" = "Endothelial") 

Biocols = c("#a8cee0","#fad1e0","#d3bad9","#caeac2","#65c2a4","#fdd0a2","#89a6af","#1b79af","#DD6E57","#B2182B")

p = DimPlot(pbmc, reduction = "umap", label = T,group.by = "celltype.1",cols = Biocols)+
  tidydr::theme_dr(xlength = 0.2, 
                   ylength = 0.2,
                   arrow = arrow(length = unit(0.1, "inches"),type = "closed",ends = 'last'))+  
  theme(panel.grid = element_blank(),      
        axis.title = element_text(face = 2,hjust = 0.03))+  
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)   
ggsave("UMAP.pdf",p,width = 9, height = 6,dpi = 800)

p = DimPlot(pbmc, reduction = "umap", label = F,group.by = "celltype.1",split.by = "group",cols = Biocols)+
  #NoLegend()+  #去除图例注释（颜色对应含义）
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)+   
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank(),axis.title = element_text(face = 2))+   
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid"))
ggsave("g_umap.pdf",p,width = 10, height = 4,dpi = 800)

p = DimPlot(pbmc, reduction = "umap",label = F,group.by = "celltype.1",split.by = "orig.ident",cols = Biocols,ncol = 2)+coord_fixed()+  
  # NoLegend()+  #去除图例注释（颜色对应含义）
  labs(x = "UMAP_1", y = "UMAP_2",title = NULL)+  
  theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank(),axis.title = element_text(face = 2))+   
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid")) 
ggsave("o_umap.pdf",p,width = 10, height = 8,dpi = 800)

table(pbmc@meta.data$celltype.1)
# Endothelial Pericytes and vSMC         Fibroblast       Keratinocyte 
# 10140               3978               3590               7985 
# T and NK         DC and Mac         Melanocyte     Secretory cell 
# 3065                983                587                353 
# Mast          Neurocyte 
# 341                263 

table(pbmc@meta.data$celltype.1, pbmc@meta.data$orig.ident)
# AA1  AA2 NOR1 NOR2
# Endothelial        4435 2324 1279 2102
# Pericytes and vSMC 1614 1059  749  556
# Fibroblast         1097 1544  540  409
# Keratinocyte       2321 3109 1259 1296
# T and NK            927  665  809  664
# DC and Mac          305  167  312  199
# Melanocyte          242  176  103   66
# Secretory cell      154   63   61   75
# Mast                 67   84  126   64
# Neurocyte           165   53   18   27

table(pbmc@meta.data$celltype.1, pbmc@meta.data$group)
# AA  NOR
# Endothelial        6759 3381
# Pericytes and vSMC 2673 1305
# Fibroblast         2641  949
# Keratinocyte       5430 2555
# T and NK           1592 1473
# DC and Mac          472  511
# Melanocyte          418  169
# Secretory cell      217  136
# Mast                151  190
# Neurocyte           218   45

#堆叠柱状图(orig.ident.celltype.1 AA12/NOR12)
#1.搭配颜色
color_cluster=c("#a8cee0","#fad1e0","#d3bad9","#caeac2","#65c2a4","#fdd0a2","#89a6af","#1b79af","#DD6E57","#B2182B")
show_col(color_cluster)#可以查看下配色搭配
#2.从Seurat对象获取各样本/各组的每种细胞类型的细胞数
Idents(pbmc)<-"celltype.1"
table(Idents(pbmc),pbmc$orig.ident)
Cellratio <- prop.table(table(Idents(pbmc),pbmc$orig.ident),margin=2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio)<-c("celltype","sample","ratio")
#3.利用ggalluvial包
p<-ggplot(Cellratio,aes(x=sample,y=ratio,fill=celltype,stratum=celltype,alluvium=celltype))+
  geom_col(width=0.4,color=NA)+
  geom_flow(width=0.4,alpha=0.2,knot.pos=0)+
  scale_fill_manual(values=color_cluster)+
  theme_classic()+
  theme(panel.border=element_rect(fill=NA,color="black",size=0.5,linetype="solid"))
# theme(legend.position='none')#取消图例展示
ggsave(plot=p,"orig.ident.cell.pdf",width=10,height=8)

#堆叠柱状图(group.celltype.1 AA/NOR)
table(Idents(pbmc),pbmc$group)
Cellratio <- prop.table(table(Idents(pbmc),pbmc$group),margin=2)
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio)<-c("celltype","sample","ratio")
p<-ggplot(Cellratio,aes(x=sample,y=ratio,fill=celltype,stratum=celltype,alluvium=celltype))+
  geom_col(width=0.4,color=NA)+
  geom_flow(width=0.4,alpha=0.2,knot.pos=0)+
  scale_fill_manual(values=color_cluster)+
  theme_classic()+
  theme(panel.border=element_rect(fill=NA,color="black",size=0.5,linetype="solid"))
# theme(legend.position='none')#取消图例展示
ggsave(plot=p,"group.cell.pdf",width=10,height=8)

#注释后查看基因
Idents(pbmc) = "celltype.1"
table(Idents(pbmc))
marker_list <- 'NRXN1, SCN7A, CADM1, TPSB2, CPA3, CTSG, DCD, SCGB1B2P, SCGB1D2, SCGB2A2, TYRP1, PMEL, DCT, MLANA, CD68, CD1C, CLEC10A, LYZ, CD3D, CD3G, CD8A, NKG7, KRT1, KRT10, KRT5, KRT14, DCN, CFD, APOD, TAGLN, ACTA2, TPM2, MYL9, CD93, ACKR1, AQP1'
markers <- as.character(unlist(strsplit(marker_list,split=", ")))
width <- length(markers)*0.25+1
height <- length(levels(pbmc))*0.2+2
p <- DotPlot(pbmc, features = markers,) + RotatedAxis()+labs(x = NULL, y = NULL)+
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=1, linetype="solid"))+ ##加边框 [Package Seurat version 5.1.0 Index]
  theme(axis.text=element_text(size=12),axis.title.x=element_text(size=12),axis.title.y=element_text(size=12),legend.text=element_text(size=8),legend.title=element_text(size=8),legend.key.size=unit(0.13, "inches"))+
  scale_color_gradientn(values = seq(0, 1, 1/7), colours = c('#337AB7',"#4E99C7","#A7CFE4","#D1E5F0","#FCD5BF","#F09C7B","#DD6E57","#B2182B"))  # 应用自定义的颜色渐变
ggsave("删减后注释点图.pdf", p, width = 15, height = 6)
#保存
saveRDS(pbmc,"5ANNOTATION.rds")
####Fig2####
#加载
library(Seurat)
library(ggplot2)
library(readr)
library(org.Hs.eg.db)
library(GOplot)
library(enrichplot)
library(clusterProfiler)
# library(grid)
# library(dplyr)
# library(stringr)
# library(patchwork)

#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/8GOKEGG/总") 
getwd()
#读取
sco = readRDS("/home/lianyi/WFsxhxj/AANOR12/5ANNOTATION/5ANNOTATION.rds")
#直接调用GOKEGG.R函数，默认为sco,需要调整工作目录以及读取对象
source("/home/lianyi/WFsxhxj/AANOR12/8GOKEGG/GOKEGG.R") ##需要注意logfc.threshold = 0.5,min.pct = 0.2
#根据KEGG的表格改图，显示差异基因
df <- data.table::fread("AA.KEGG.csv",data.table = F) 
df <- data.table::fread("NOR.KEGG.csv",data.table = F)
source("/home/lianyi/WFsxhxj/AANOR12/8GOKEGG/KEGG改图.R") 
#保存图片
ggsave(plot=p,"AA.KEGG改.pdf",width=10,height=7)

####GO
library(tidyverse)
library(clusterProfiler)
library(ggplot2)
library(ggforce)
df <- data.table::fread("AA.GO.csv",data.table = F)
df <- df %>%
  group_by(ONTOLOGY) %>%
  slice_head(n = 10) %>% #本质是看pvalue排序
  arrange(pvalue) %>%
  group_by(ONTOLOGY)
##比例计算
ratio <- lapply(df$GeneRatio,function(x){
  as.numeric(eval(parse(text = x)))
}) %>% unlist()
df$ratio <- ratio
df$Description <- factor(df$Description,levels = df$Description)

##绘图(有黄色折线)
p <- ggplot(df) + 
  ggforce::geom_link(aes(x = 0,y = Description,
                         xend = -log10(pvalue),yend = Description,
                         color = ONTOLOGY,
                         size = after_stat(index)),
                     n = 500, show.legend = F) +
  geom_point(aes(x = -log10(pvalue),y = Description),
             color = "black",fill = "white",
             size = 5,shape = 21) +
  geom_line(aes(x = ratio*100,y = Description,group = 1),
            orientation = "y",linewidth = 1,color = "#EFC000FF") +
  scale_x_continuous(sec.axis = sec_axis(~./100,
                                         labels = scales::label_percent())) +
  theme(strip.text = element_text(size = 12,face = "bold"),
        strip.background = element_rect(fill = NA,color = 'black'),
        plot.title = element_text(hjust = 0.5,size = 16,color="black",vjust = 4),
        axis.text = element_text(size = 12,color="black"),
        axis.title.x = element_text(size = 14,color="black"),
        panel.grid = element_blank(),
        panel.background = element_blank(),
        panel.border = element_rect(fill=NA,color="black",linetype = 1)) +
  labs(x = "-log10 Pvalue",y = NULL) +
  facet_wrap(~ONTOLOGY,scales = "free",ncol = 1) +
  scale_color_manual(values = c("#A6CEE3","#B2DF8A","#FCCDE5"))
ggsave(plot=p,"AA.GO改.pdf",width=10,height=7)
####Fig3####
#加载
library(Seurat)
library(ggplot2)
library(readr)
library(devtools)
library(GSEABase)
library(enrichplot)
library(clusterProfiler)
#工作目录
setwd("/home/lianyi/WFsxhxj/AANOR12/9GSEA")
getwd()

#读取
pbmc = readRDS("/home/lianyi/WFsxhxj/AANOR12/5ANNOTATION/5ANNOTATION.rds")
#矩阵
DefaultAssay(pbmc)
Idents(pbmc)="group"
table(Idents(pbmc))
#寻找每个细胞类型的markers
markers3 <- FindAllMarkers(pbmc)
#/是目录的操作符
markers3$cluster = gsub("Basal/intermediate","Basal.intermediate",markers3$cluster)

#AA/NOR 富集于AA(h.all.v2023.2.Hs.symbols_modify.gmt)
##加载R包
library(GseaVis)
library(tidyverse)
library(RColorBrewer)
##富集于AA
geneAA = subset(markers3,markers3$cluster == "AA")
gene = rownames(geneAA)
gene = bitr(gene,
            fromType = 'SYMBOL',
            toType = 'ENTREZID',
            OrgDb = 'org.Hs.eg.db')
gene <- dplyr::distinct(gene,SYMBOL,.keep_all = T)
gene_df <- data.frame(logFC = geneAA$avg_log2FC,
                      SYMBOL = rownames(geneAA))
gene_df <- merge(gene_df,gene,by = 'SYMBOL')
genelist <- gene_df$logFC
names(genelist) <- gene_df$SYMBOL
genelist <- sort(genelist,decreasing = T)
##GSEA富集
hallmarks <- read.gmt('h.all.v2023.2.Hs.symbols_modify.gmt')
y <- GSEA(genelist,TERM2GENE = hallmarks,pvalueCutoff = 0.05)
# y@result$qvalue <- p.adjust(y@result$pvalue, method = "BY")
yd <- as.data.frame(y)
#保存
write.csv(yd,file="AA富集通路.csv")
saveRDS(y,"AA富集通路.rds")
#读取
y <- readRDS("AA富集通路.rds")
#选取yd中的13679免疫相关
geneSetID = c(y@result$Description[1],
              y@result$Description[3],
              y@result$Description[6],
              y@result$Description[7],
              y@result$Description[9])
mygene <- c(NA,
            NA,
            NA,
            NA,
            NA,
            'CD4','CD8A','IL2RA','IL2RG')

mulcol<- c("#B2182B","#DD6E57","#F09C7B","#FCD5BF",'#337AB7')
p <- gseaNb(object = y,
            geneSetID = geneSetID,
            curveCol= mulcol,
            addGene = mygene,
            subPlot = 2,addPval = T,pvalX = 1,pvalY = 1,
            rmSegment = T,newGsea = F)
#添加标题
p <- p + ggtitle("Enriched in AA(Immune related)")
#保存
ggsave(plot=p,"Enriched in AA(Immune related).pdf",width=12,height=7)

#选取yd中的2，7,13纤维化相关
geneSetID = c(y@result$Description[2],
              y@result$Description[7],
              y@result$Description[13])
mygene <- c('CXCL8','IL6','VEGFA',"COL1A1",
            'JUNB','KL10','PMEPA1',
            'CCL2','CXCL8','IL6','IL1B',"CCL20")
mulcol<- c("#33A02C","#78D3AC","#B2DF8A")
p <- gseaNb(object = y,
            # termWidth = 20,
            # legend.position = c(0.85,0.8), 调整 term name位置
            geneSetID = geneSetID,
            curveCol= mulcol,
            subPlot = 2,
            addPval = T,
            addGene = mygene,
            htCol = c("#78D3AC","#74C1F0"), 
            pvalX = 1,pvalY = 1)
#添加标题
p <- p + ggtitle("Enriched in AA(Fibrosis related)")
#保存
ggsave(plot=p,"Enriched in AA(Fibrosis related).pdf",width=12,height=7)


#选取yd中的 8 10 11 15增殖凋亡(proliferation and apoptosis)相关
mulcol<- c("#9180ac","#C2B4D4","#AECBE1","#8ab1d2")
p <- gseaNb(object = y,
            geneSetID = c(y@result$Description[8],y@result$Description[10],y@result$Description[11],y@result$Description[15]),curveCol= mulcol,
            subPlot = 2,addPval = T,pvalX = 1,pvalY = 1,htCol = c("#9180ac","#8ab1d2"),
            rmSegment = T,newGsea = F)
#添加标题
p <- p + ggtitle("Enriched in AA(proliferation and apoptosis)")
#保存
ggsave(plot=p,"Enriched in AA(proliferation and apoptosis).pdf",width=12,height=7)

#选取yd中的 4 5 12 14其他(others)相关
mulcol<- c("#A6CEE3", "#7BCCC4", "#B2DF8A", "#FDBF6F")
p <- gseaNb(object = y,
            geneSetID = c(y@result$Description[4],y@result$Description[5],y@result$Description[12],y@result$Description[14]),curveCol= mulcol,
            subPlot = 2,addPval = T,pvalX = 1,pvalY = 1,htCol = c("#A6CEE3","#FDBF6F"),
            rmSegment = T,newGsea = F)
#添加标题
p <- p + ggtitle("Enriched in AA(others)")
#保存
ggsave(plot=p,"Enriched in AA(others).pdf",width=12,height=7)

#AA/NOR 富集于AA(JAK.gmt)
##富集于AA
markers3 <- readRDS("~/WFsxhxj/AANOR12/9GSEA/markers3.rds")
geneAA = subset(markers3,markers3$cluster == "AA")
gene = rownames(geneAA)
gene = bitr(gene,
            fromType = 'SYMBOL',
            toType = 'ENTREZID',
            OrgDb = 'org.Hs.eg.db')
gene <- dplyr::distinct(gene,SYMBOL,.keep_all = T)
gene_df <- data.frame(logFC = geneAA$avg_log2FC,
                      SYMBOL = rownames(geneAA))
gene_df <- merge(gene_df,gene,by = 'SYMBOL')
genelist <- gene_df$logFC
names(genelist) <- gene_df$SYMBOL
genelist <- sort(genelist,decreasing = T)
##GSEA富集
hallmarks <- read.gmt('JAK.gmt')
y <- GSEA(genelist,TERM2GENE = hallmarks,pvalueCutoff = 0.05)
y@result$qvalue <- p.adjust(y@result$pvalue, method = "BY")
yd <- as.data.frame(y)
#保存
write.csv(yd,file="AA富集JAK通路.csv")
saveRDS(y,"AA富集JAK通路.rds")


color <- c("#A6CEE3", "#1F78B4")
mygene <- c('JAK3','IL2RG','IL21R','IL2RA','IL9R','IL7R')
##绘图（对接ggplot2）
p <- gseaNb(object = y,
            # termWidth = 20,
            # legend.position = c(0.85,0.8),
            geneSetID = 'IL2 family to Jak-STAT signaling pathway',
            curveCol= color,
            subPlot = 2,
            addPval = T,
            addGene = mygene,
            htCol = c("#78D3AC","#74C1F0"), 
            pvalX = 0.15,pvalY = 0.05)
#添加标题
p <- p + ggtitle("Enriched in AA(JAK-STAT)")
ggsave(plot=p,"Enriched in AA(JAK-STAT).pdf",width=12,height=7)
####Fig4####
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


####Fig5####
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










####S3####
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






