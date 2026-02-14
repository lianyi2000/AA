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