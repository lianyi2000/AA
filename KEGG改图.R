#KEGG改图（柱状图，显示富集的差异基因）
#df <- data.table::fread("AA.KEGG.csv",data.table = F)
df$DescriptionID <- paste(df$Description, ":", df$geneID, sep = "")
df$log_p <- -log10(df$pvalue)
df$Description <- factor(df$Description,levels = rev(df$Description))
df$geneID <- gsub("\\/", ", ",df$geneID)
df <- df %>% 
  top_n(n = 30, wt = -pvalue) 
##绘图
p <- ggplot(df, aes(x= log_p, y= reorder(Description,log_p), fill=log_p)) +
  scale_fill_distiller(palette = "YlGnBu", direction = 1) +
  geom_bar(stat = 'identity', width = 0.4, alpha = 0.5) +  #调整彩带宽度及颜色深浅
  scale_x_continuous(expand = c(0,0)) + 
  labs(x = "-Log10(pvalue)",y = NULL,title = NULL) +
  geom_text(size=4, aes(x = 0.05, label = geneID), hjust = 0) + #调整彩带内字体大小及内容
  theme(axis.title = element_text(size = 14),
        axis.text = element_text(size = 12,color = 'black'),
        axis.text.y = element_text(size = 14), ##调整y轴字体大小
        axis.ticks = element_blank(),
        axis.line = element_line(size=0.6, colour = "black") ,
        panel.background = element_blank(),
        legend.position = 'none')

