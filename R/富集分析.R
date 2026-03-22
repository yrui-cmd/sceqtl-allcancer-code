library(tidyverse)        # 数据清洗与可视化核心包（包含 ggplot2, dplyr 等）
library(readxl)           # 用于读取Excel文件
library(patchwork)        # 用于拼图（plot_grid）
library(ggrepel)          # 用于添加标签，避免文字重叠
library(ggtext)
library(clusterProfiler)
library(org.Hs.eg.db)
library(aPEAR)
disease='Rectal cancer'
setwd("PATH_TO_PROJECT_ROOT")
cc=lapply(list.files(pattern = '_Z_KO.csv$'),fread)
cc=rbindlist(cc)
hj=unlist(sub('_Z_KO.csv','',list.files(pattern = '_Z_KO.csv$')))
gene_down=cc[cc$p.value<0.05,]$gene
gene_down=gene_down[!gene_down %in% hj]
# 使用clusterProfiler包进行GO富集分析
ego_down <- enrichGO(gene          = gene_down,
                     keyType       = "SYMBOL",
                     OrgDb         = org.Hs.eg.db,
                     pAdjustMethod = "BH",
                     ont           = "BP",
                     pvalueCutoff  = 0.05,
                     qvalueCutoff  = 0.05,
                     readable      = TRUE,
                     maxGSSize     = 1500)
ego_down_plot_data <- ego_down@result %>% filter(qvalue < 0.05)
print(ego_down_plot_data$Description)

# 使用aPEAR包进行网络图绘制
p2 <- enrichmentNetwork(ego_down_plot_data, 
                        simMethod = 'jaccard',
                        drawEllipses = TRUE, 
                        fontSize = 4.5)

p3 <- p2 + 
  scale_color_gradient(low = "blue", high = "white") +
  ggtitle(disease)
pdf(paste0(disease,'_GO_BP.pdf'),7,7)
print(p3)
dev.off()
