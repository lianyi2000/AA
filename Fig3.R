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