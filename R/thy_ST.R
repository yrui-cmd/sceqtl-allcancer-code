
# Set working directory
setwd("PATH_TO_PROJECT_ROOT")

# Define samples and their prefixes (assuming files are decompressed)
samples <- c("PTC-1", "PTC-2", "PTC-3", "PTC-4", 
             "LPTC-1", "LPTC-2", "LPTC-3", "LPTC-4", 
             "ATC-1", "ATC-2", "ATC-3", "ATC-4")

prefixes <- c("GSM7980864_PTC-1_visium_", "GSM7980865_PTC-2_visium_", "GSM7980866_PTC-3_visium_", "GSM7980867_PTC-4_visium_",
              "GSM7980868_LPTC-1_visium_", "GSM7980869_LPTC-2_visium_", "GSM7980870_LPTC-3_visium_", "GSM7980871_LPTC-4_visium_",
              "GSM7980872_ATC-1_visium_", "GSM7980873_ATC-2_visium_", "GSM7980874_ATC-3_visium_", "GSM7980875_ATC-4_visium_")

# Loop through each sample
for (i in 1:length(samples)) {
  sample <- samples[i]
  prefix <- prefixes[i]
  
  # Create subdirectories if they don't exist
  dir.create(file.path(sample, "filtered_feature_bc_matrix"), recursive = TRUE)
  dir.create(file.path(sample, "spatial"), recursive = TRUE)
  
  # Move/rename matrix files
  file.rename(paste0(prefix, "barcodes.tsv"), file.path(sample, "filtered_feature_bc_matrix", "barcodes.tsv"))
  file.rename(paste0(prefix, "features.tsv"), file.path(sample, "filtered_feature_bc_matrix", "features.tsv"))
  file.rename(paste0(prefix, "matrix.mtx"), file.path(sample, "filtered_feature_bc_matrix", "matrix.mtx"))
  
  # Move/rename spatial files
  file.rename(paste0(prefix, "tissue_positions_list.csv"), file.path(sample, "spatial", "tissue_positions_list.csv"))
  file.rename(paste0(prefix, "scalefactors_json.json"), file.path(sample, "spatial", "scalefactors_json.json"))
  file.rename(paste0(prefix, "tissue_hires_image.png"), file.path(sample, "spatial", "tissue_hires_image.png"))
}

# Verify (optional: list directories)
list.dirs(recursive = FALSE)







##加载包
library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)

library(Seurat)
library(hdf5r)
library(Seurat)

library(Seurat)
Load10X_Spatial_change <- function(data.dir, filename = "filtered_feature_bc_matrix.h5", 
                                   image.name = "tissue_lowres_image.png",
                                   assay = "Spatial", slice = "slice1", filter.matrix = TRUE, 
                                   to.upper = FALSE, image = NULL, ...) 
{
  if (length(x = data.dir) > 1) {
    warning("'Load10X_Spatial' accepts only one 'data.dir'", 
            immediate. = TRUE)
    data.dir <- data.dir[1]
  }
  if(grepl("h5", filename )){
    data <- Read10X_h5(filename = file.path(data.dir, filename), 
                       ...)
  } else {
    #data = Read10X(filtered_dir)
    data = Read10X(paste(data.dir, filename,sep = "/") )
  }
  if (to.upper) {
    rownames(x = data) <- toupper(x = rownames(x = data))
  }
  object <- CreateSeuratObject(counts = data, assay = assay)
  if (is.null(x = image)) {
    image <- Read10X_Image(image.dir = file.path(data.dir, 
                                                 "spatial"), 
                           image.name = image.name,
                           filter.matrix = filter.matrix)
  }
  else {
    if (!inherits(x = image, what = "VisiumV1")) 
      stop("Image must be an object of class 'VisiumV1'.")
  }
  image <- image[Cells(x = object)]
  DefaultAssay(object = image) <- assay
  object[[slice]] <- image
  if(image.name == "tissue_lowres_image.png") {
    object = object
  }else {
    object@images[[1]]@scale.factors$lowres = object@images[[1]]@scale.factors$hires
    #object@images$slice1@scale.factors$lowres = object@images$slice1@scale.factors$hires
    
  }
  return(object)
}

# Base directory
base_dir <-"PATH_TO_LOCAL_FILE"

# Sample names
samples <- c("PTC-3")

# Load all into a list
spatial_objs <- list()
for (sample in samples) {
  data_dir <- file.path(base_dir, sample)
  spatial_objs[[sample]] <- Load10X_Spatial_change(data_dir,
                                                   filename = "filtered_feature_bc_matrix",  # Directory mode for mtx
                                                   image.name = "tissue_hires_image.png",    # High-res image
                                                   assay = "Spatial", slice = sample, filter.matrix = TRUE,
                                                   to.upper = FALSE, image = NULL)

}

merged_spatial <- merge(spatial_objs[[1]], y = spatial_objs[2:length(spatial_objs)], 
                        add.cell.ids = samples, project = "GSE250521_Thyroid_ST")
dir.create('PATH_TO_LOCAL_FILE')
setwd("PATH_TO_PROJECT_ROOT")

##查看数据

##加载包
library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
rm(list = ls())
## 读入数据

library(Seurat)
library(hdf5r)
library(Seurat)

library(Seurat)
Load10X_Spatial_change <- function(data.dir, filename = "filtered_feature_bc_matrix.h5", 
                                   image.name = "tissue_lowres_image.png",
                                   assay = "Spatial", slice = "slice1", filter.matrix = TRUE, 
                                   to.upper = FALSE, image = NULL, ...) 
{
  if (length(x = data.dir) > 1) {
    warning("'Load10X_Spatial' accepts only one 'data.dir'", 
            immediate. = TRUE)
    data.dir <- data.dir[1]
  }
  if(grepl("h5", filename )){
    data <- Read10X_h5(filename = file.path(data.dir, filename), 
                       ...)
  } else {
    #data = Read10X(filtered_dir)
    data = Read10X(paste(data.dir, filename,sep = "/") )
  }
  if (to.upper) {
    rownames(x = data) <- toupper(x = rownames(x = data))
  }
  object <- CreateSeuratObject(counts = data, assay = assay)
  if (is.null(x = image)) {
    image <- Read10X_Image(image.dir = file.path(data.dir, 
                                                 "spatial"), 
                           image.name = image.name,
                           filter.matrix = filter.matrix)
  }
  else {
    if (!inherits(x = image, what = "VisiumV1")) 
      stop("Image must be an object of class 'VisiumV1'.")
  }
  image <- image[Cells(x = object)]
  DefaultAssay(object = image) <- assay
  object[[slice]] <- image
  if(image.name == "tissue_lowres_image.png") {
    object = object
  }else {
    object@images[[1]]@scale.factors$lowres = object@images[[1]]@scale.factors$hires
    #object@images$slice1@scale.factors$lowres = object@images$slice1@scale.factors$hires
    
  }
  return(object)
}


# install.packages("hdf5r")
library(hdf5r)
brain<-Load10X_Spatial_change('PATH_TO_LOCAL_FILE', filename = "filtered_feature_bc_matrix", 
                              image.name = "tissue_hires_image.png",
                              assay = "Spatial", slice = "slice1", filter.matrix = TRUE, 
                              to.upper = FALSE, image = NULL)




setwd("PATH_TO_PROJECT_ROOT")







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





## 与单细胞转录组数据整合进行联合分析，读入数据（该数据很大，1个G，同时需要翻墙，建议大家网络好时下载）
allen_reference <- readRDS("PATH_TO_LOCAL_FILE")
gc()
##直接对这个数据进行SCTransform提示问题，安装下面新的sctransform包，安装过程提示更新包最好更新，如出现提示某个包有问题用install.packages安装就好，缺啥补啥。
#remotes::install_github("ChristophH/sctransform@develop")##安装可能提示问题，可以试着去library下把之前的sctransform删掉

##对单细胞转录组数据进行SCTransform，RunPCA和RunUMAP

##FindAnchors----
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
saveRDS(CRC_HD,'thy_CRC_HD.rds')
colours <- c(
  "#F2E8C6", # 米白色
  "#D4A373", "#FF9A76", # 浅棕色
  "#A8D5BA", # 薄荷绿
  "#6CB9A6",  # 深紫色
  # 珊瑚橙
  # 玫瑰红
  "#55697D", # 蓝灰色
  "#C6D37C", # 柠檬绿
  #"#34688D", # 午夜蓝
  "#A8A095", # 浅灰棕 
  "#5AAE61",
  "#1B7837","#E2D200"
  
)
pdf('spa.pdf',width = 7,height = 7)
SpatialPlot(CRC_HD, group.by = 'predicted.id',pt.size.factor = 2,image.alpha = 0) & scale_fill_manual(values=colours)
dev.off()

gene=gene=c(c(
              'NEIL2','RPS10'
              
),'FOXM1', 'FOXP3')
pdf('spa.gene.pdf',width = 14,height = 7)
SpatialFeaturePlot  (CRC_HD,features =gene,ncol = 3,image.alpha = 0,pt.size.factor = 2)
dev.off()


