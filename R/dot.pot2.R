
library(Seurat)
library(ggplot2)
library(viridis)
setwd("PATH_TO_PROJECT_ROOT")
seu.obj1=readRDS('all_anno_seu.obj1.RDS')
Idents(seu.obj1)=seu.obj1$subcelltype
pdf("aimgene2.dot.pdf", width = 10, height =10)
library(scCustomize)
DotPlot(seu.obj1, features = c('HSPA1B',
                               'LTA',
                               'APOM',
                               'C2',
                               'SKIV2L',
                               
                               'SLC44A4',
                               'TNF','RXRB','AGER','B3GALT4'
),
cols = c("#F7F7F7", "#D6604D"),  # 红白渐变
dot.scale = 6,
scale = TRUE) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, size = 10),
    axis.text.y = element_text(face = "italic", size = 12),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(title = "PBMC Marker Expression") +
  scale_color_viridis(option = "C") +
  scale_size_continuous(range = c(2, 20))
dev.off()


