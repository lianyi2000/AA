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