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