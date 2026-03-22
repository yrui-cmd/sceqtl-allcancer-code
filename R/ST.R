##加载包
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
rm(list = ls())
## 读入数据

library(Seurat)
library(hdf5r)
library(Seurat)

library(Seurat)


setwd("PATH_TO_PROJECT_ROOT")

##查看数据
brain=readRDS('P8T_Spatial.rds.gz')
head(brain@meta.data)
##查看图像坐标信息

coordinates <- brain@images$image@coordinates
head(coordinates)

brain1 <- subset(brain, subset = nFeature_Spatial > 200)

##数据标准化sctransform，sctransform将数据标准化，检测高方差特征high-variance features，归一化，并将数据存储在SCTassay中。
brain1 <- SCTransform(brain1, assay = "Spatial", verbose = FALSE)

brain1 <- RunPCA(brain1, assay = "SCT", verbose = FALSE)

brain1 <- FindNeighbors(brain1, reduction = "pca", dims = 1:9)
brain1 <- FindClusters(brain1, verbose = FALSE)
brain1 <- RunUMAP(brain1, reduction = "pca", dims = 1:9)

CRC_HD=brain1



library(Hmisc)
d.all=AddModuleScore(CRC_HD,
                     features = list(c("BLNK", "BOK", "CCL2", "CCL23", "CCL4", "CCR7", "CX3CL1", "CXCL10", 
                                  "CXCL9", "IFNAR1", "IFNB1", "IFRD1", "IL12B", "IL13", "IL17D", 
                                  "IL23R", "IL2RG", "IL4", "IL4I1", "IL6", "IL7R", "IL9", "IRF7", 
                                  "IRGM", "LCP2", "LY6D", "NFKB1", "PIAS2", "PIAS3", "STAT4", "VPREB3", 
                                  "XCL1")),
                     name = "immunity_inhibition")
#结果保存在这里
colnames(d.all@meta.data)
d.all$immunity_inhibition1
#默认的slot为"SCT"中的 data slot
DefaultAssay(d.all)
d.all@assays$SCT@counts[1:19,1:3]
d.all@assays$SCT@data[1:19,1:3]
d.all@assays$SCT@scale.data[1:19,1:3]

pdf('breast_inhibition.pdf',width = 14,height = 7)
SpatialFeaturePlot(d.all,features = "immunity_inhibition1", slot = "scale.data")+ 
  ggtitle('immunity_inhibition1')
dev.off()

library(clusterProfiler)

# gmt 文件路径
gmt_file <- "PATH_TO_LOCAL_FILE"

# 读取 gmt
gmt_df <- read.gmt(gmt_file)
# 看一下结构
dput(unique(gmt_df$gene))

