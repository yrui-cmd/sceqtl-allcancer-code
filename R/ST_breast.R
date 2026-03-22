library(Seurat)

# 设置工作目录
setwd("PATH_TO_PROJECT_ROOT")

# 定义样本和对应的数字标签（从文件名提取）
samples <- data.frame(
  dir = c("GSM8825744", "GSM8825745", "GSM8825746", "GSM8825747", "GSM8825748", "GSM8825749"),
  label = c("3984", "30215", "43666", "49129", "77137", "77365")
)

# 为每个样本创建子文件夹并移动文件
for (i in 1:nrow(samples)) {
  sample <- samples$dir[i]
  clabel <- samples$label[i]
  
  sample_dir <- sample
  dir.create(sample_dir, showWarnings = FALSE)
  
  # 创建 filtered_feature_bc_matrix/ 用于计数矩阵（保持 .gz 不解压）
  matrix_dir <- paste0(sample_dir, "/filtered_feature_bc_matrix")
  dir.create(matrix_dir, showWarnings = FALSE)
  
  system(paste0("mv ", sample, "_", clabel, "_barcodes.tsv.gz ", matrix_dir, "/barcodes.tsv.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_features.tsv.gz ", matrix_dir, "/features.tsv.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_matrix.mtx.gz ", matrix_dir, "/matrix.mtx.gz 2>/dev/null || true"))
  
  # 创建 spatial/ 并移动空间文件，然后解压 .gz
  spatial_dir <- paste0(sample_dir, "/spatial")
  dir.create(spatial_dir, showWarnings = FALSE)
  
  system(paste0("mv ", sample, "_", clabel, "_tissue_hires_image.png.gz ", spatial_dir, "/tissue_hires_image.png.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_tissue_lowres_image.png.gz ", spatial_dir, "/tissue_lowres_image.png.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_tissue_positions_list.csv.gz ", spatial_dir, "/tissue_positions_list.csv.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_scalefactors_json.json.gz ", spatial_dir, "/scalefactors_json.json.gz 2>/dev/null || true"))
  
  # 只解压 spatial/ 中的 .gz 文件（计数矩阵保持 .gz）
  system(paste0("gunzip ", spatial_dir, "/*.gz 2>/dev/null || true"))
}

library(hdf5r)
brain<-Load10X_Spatial_change('PATH_TO_LOCAL_FILE', filename = "filtered_feature_bc_matrix", 
                              image.name = "tissue_hires_image.png",
                              assay = "Spatial", slice = "slice1", filter.matrix = TRUE, 
                              to.upper = FALSE, image = NULL)





dir.create('PATH_TO_LOCAL_FILE')

setwd("PATH_TO_PROJECT_ROOT")

##查看数据
brain
head(brain@meta.data)
##查看图像坐标信息

coordinates <- brain@images$slice1@boundaries$centroids@coords
head(coordinates)


library(Seurat)
library(ggplot2)
library(patchwork)

# Create the plots
plot1 <- VlnPlot(brain, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(brain, features = "nCount_Spatial") + theme(legend.position = "right")

# Combine the plots
combined_plot <- wrap_plots(plot1, plot2)

# Save the combined plot to a PDF
ggsave("combined_plots0.pdf", plot = combined_plot, width = 10, height = 8)


##gene数目统计画图
# Create the first pair of plots
plot1 <- VlnPlot(brain, features = "nFeature_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(brain, features = "nFeature_Spatial") + theme(legend.position = "right")
combined_plot1 <- wrap_plots(plot1, plot2)

# Create mitochondrial statistics
brain[["percent.mt"]] <- PercentageFeatureSet(brain, pattern = "^mt[-]")

# Create the second pair of plots
plot1 <- VlnPlot(brain, features = "percent.mt", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(brain, features = "percent.mt") + theme(legend.position = "right")
combined_plot2 <- wrap_plots(plot1, plot2)

# Save the combined plots to a PDF
ggsave("combined_plots.pdf", plot = combined_plot1, width = 10, height = 8)
ggsave("combined_plots_mito.pdf", plot = combined_plot2, width = 10, height = 8)


##数据过滤：做单细胞RNAseq我们都会根据UMI、基因数、线粒体比例等进行过滤，那么做空间转录组数据分析其实我们也可以按这样的方式来过滤。具体的过滤条件需要根据具体样本数据来定，没有固定的标准。
##比如这个样本我们可以设置过滤条件：① 基因数大于200，小于7500 ② UMI数大于1000，小于60000 ③ 线粒体比例小于25%
#brain1 <- subset(brain, subset = nFeature_Spatial > 200 & nFeature_Spatial <7500 & nCount_Spatial > 1000 & nCount_Spatial < 60000 & percent.mt < 25)
brain1 <- subset(brain, subset = nFeature_Spatial > 200)


# View the filtered data
brain1

##展示过滤后UMI分布图。（过滤之后组织图像里面可能会缺几块，显得丑。因此过滤数据可以减少异常点，减少对后面聚类结果的影响；不过滤数据可以让组织图像保持完整性，绘图更好看一点）
plot1 <- VlnPlot(brain1, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(brain1, features = "nCount_Spatial") + theme(legend.position = "right")


# 保存为PDF文件
ggsave("UMI_Distribution.pdf", plot = wrap_plots(plot1, plot2), width = 10, height = 8)

##数据标准化sctransform，sctransform将数据标准化，检测高方差特征high-variance features，归一化，并将数据存储在SCTassay中。
brain1 <- SCTransform(brain1, assay = "Spatial", verbose = FALSE)


##降维，聚类和可视化：与scRNA-seq分析相同的工作流程，对RNA表达数据进行降维和聚类
## 注意：和scRNAseq聚类方式一样（Louvain聚类）这种聚类方法最容易实现，但是不够精确。
## (BayesSpace聚类等效果会更好)
brain1 <- RunPCA(brain1, assay = "SCT", verbose = FALSE)

##如需查看PCA主成分选取个数，参考单细胞转录组方法，通过肘部图（碎石图）,基于每个主成分对方差解释率的排名选取合适主成分个数。

p0=ElbowPlot(brain1,ndims = 50)
ggsave("ElbowPlot_Plot.pdf", plot = p0, width = 10, height = 8)





##聚类及UMAP
brain1 <- FindNeighbors(brain1, reduction = "pca", dims = 1:9)
brain1 <- FindClusters(brain1, verbose = FALSE)
brain1 <- RunUMAP(brain1, reduction = "pca", dims = 1:9)

##在UMAP空间(使用DimPlot)或使用SpatialDimPlot将聚类clustering的结果显示在图像上
p1 <- DimPlot(brain1, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(brain1, label = TRUE, label.size = 3)

# p1+p2
p <- p1|p2
ggsave(filename = "Spatial_plot.pdf", p, wi = 14, he = 6)



allen_reference=readRDS('PATH_TO_LOCAL_FILE')
CRC_HD=brain1
anchors <- FindTransferAnchors(reference = allen_reference, 
                               query = CRC_HD, 
                               npcs = 30,
                               recompute.residuals = FALSE)

predictions <- TransferData(anchorset = anchors, 
                            refdata = allen_reference$subcelltype,
                            prediction.assay = F)

table(predictions$predicted.id)
pred<-predictions[,1, drop = FALSE]

CRC_HD <- AddMetaData(object = CRC_HD, metadata =pred)
saveRDS(CRC_HD,'breast_CRC_HD.rds')










