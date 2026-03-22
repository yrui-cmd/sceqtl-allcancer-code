

library(dplyr)
library(Seurat)

library(Seurat)
library(tidyverse)
library(patchwork)

library(data.table)
# Set the main directory where you want to store the patient folders
main_directory <- "PATH_TO_LOCAL_FILE"
setwd(main_directory)
library(Seurat)
# 读取每个样本的 10x 数据
exprmatrix=fread('GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz',data.table = F)
metadata=fread('GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz',data.table = F)

rownames(metadata)=metadata$Index
rownames(exprmatrix)=exprmatrix$Index
exprmatrix=exprmatrix[,-1]
seurat_pt <- CreateSeuratObject(counts = exprmatrix, meta.data =metadata )


head(seurat_pt@meta.data)
dir.create('PATH_TO_LOCAL_FILE')
setwd("PATH_TO_PROJECT_ROOT")
obj=seurat_pt
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.rp"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
obj[["percent.hb"]] <- PercentageFeatureSet(obj, pattern = "^HB[^(P)]")

head(obj@meta.data, 3)
obj$patient=obj$orig.ident




pdf("vlnplot.preclean.pdf",width = 20,height = 20)

VlnPlot(obj, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt",
                     "percent.rp",
                     "percent.hb"),
        ncol = 3,pt.size = 0.1, group.by = "orig.ident")

dev.off()


obj1 <- subset(obj, 
               subset = nFeature_RNA > 200 & 
                 nFeature_RNA < 6000 & 
                 percent.mt < 20 & nCount_RNA >= 200)

pdf("vlnplot.afterclean.pdf",width = 20,height = 20)

VlnPlot(obj1, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt",
                     "percent.rp",
                     "percent.hb"),
        ncol = 3,pt.size = 0.1, group.by = "orig.ident")

dev.off()


library(harmony)






allen_reference <- obj1
gc()
##直接对这个数据进行SCTransform提示问题，安装下面新的sctransform包，安装过程提示更新包最好更新，如出现提示某个包有问题用install.packages安装就好，缺啥补啥。
#remotes::install_github("ChristophH/sctransform@develop")##安装可能提示问题，可以试着去library下把之前的sctransform删掉

##对单细胞转录组数据进行SCTransform，RunPCA和RunUMAP
library(dplyr)
options(future.globals.maxSize = 10000 * 1024^2)  # Increase to 10GB, or adjust as necessary

allen_reference <- SCTransform(allen_reference, ncells = 100, verbose = FALSE) %>% RunPCA(verbose = FALSE) %>%RunUMAP(dims = 1:30)





saveRDS(allen_reference,'cr_allen_reference.rds')































library(Seurat)

# 设置工作目录
setwd("PATH_TO_PROJECT_ROOT")

# 定义样本和对应的 C 标签
samples <- data.frame(
  dir = c("GSM7058756", "GSM7058757", "GSM7058758", "GSM7058759"),
  label = c("C1", "C2", "C3", "C4")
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
  
  system(paste0("mv ", sample, "_", clabel, ".barcodes.tsv.gz ", matrix_dir, "/barcodes.tsv.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, ".features.tsv.gz ", matrix_dir, "/features.tsv.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, ".matrix.mtx.gz ", matrix_dir, "/matrix.mtx.gz 2>/dev/null || true"))
  
  # 创建 spatial/ 并移动空间文件，然后解压 .gz
  spatial_dir <- paste0(sample_dir, "/spatial")
  dir.create(spatial_dir, showWarnings = FALSE)
  
  system(paste0("mv ", sample, "_", clabel, "_tissue_hires_image.png.gz ", spatial_dir, "/tissue_hires_image.png.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_tissue_lowres_image.png.gz ", spatial_dir, "/tissue_lowres_image.png.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_tissue_positions_list.csv.gz ", spatial_dir, "/tissue_positions_list.csv.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_scalefactors_json.json.gz ", spatial_dir, "/scalefactors_json.json.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_aligned_fiducials.jpg.gz ", spatial_dir, "/aligned_fiducials.jpg.gz 2>/dev/null || true"))
  system(paste0("mv ", sample, "_", clabel, "_detected_tissue_image.jpg.gz ", spatial_dir, "/detected_tissue_image.jpg.gz 2>/dev/null || true"))
  
  # 只解压 spatial/ 中的 .gz 文件（计数矩阵保持 .gz）
  system(paste0("gunzip ", spatial_dir, "/*.gz 2>/dev/null || true"))
}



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
ll=list()
for( id in samples$dir){
  # install.packages("hdf5r")
library(hdf5r)
brain<-Load10X_Spatial_change(file.path('PATH_TO_LOCAL_FILE',id), filename = "filtered_feature_bc_matrix", 
                              image.name = "tissue_hires_image.png",
                              assay = "Spatial", slice = "slice1", filter.matrix = TRUE, 
                              to.upper = FALSE, image = NULL)
ll[[id]]=brain

  
}



# 合并所有样本
brain <- merge(ll[[1]], ll[2:nrow(samples)])

# 基本 QC 和可视化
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
options(future.globals.maxSize = 10000 * 1024^2)  # Increase to 10GB, or adjust as necessary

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





##FindAnchors----
allen_reference=readRDS('PATH_TO_LOCAL_FILE')
CRC_HD=brain1
anchors <- FindTransferAnchors(reference = allen_reference, 
                               query = CRC_HD, 
                               npcs = 30,
                               recompute.residuals = FALSE)

predictions <- TransferData(anchorset = anchors, 
                            refdata = allen_reference$Cell_subtype,
                            prediction.assay = F)

table(predictions$predicted.id)
pred<-predictions[,1, drop = FALSE]

CRC_HD <- AddMetaData(object = CRC_HD, metadata =pred)
saveRDS(CRC_HD,'cr_CRC_HD.rds')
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

gene=gene=c('SLC44A4','FOXM1', 'FOXP3')
pdf('spa.gene.pdf',width = 14,height = 7)
SpatialFeaturePlot  (CRC_HD,features =gene,ncol = 3,image.alpha = 0,pt.size.factor = 2)
dev.off()


