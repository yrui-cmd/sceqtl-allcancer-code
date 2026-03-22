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
brain<-Load10X_Spatial_change('PATH_TO_LOCAL_FILE', filename = "Visium_FFPE_Human_Cervical_Cancer_filtered_feature_bc_matrix.h5", 
                              image.name = "tissue_hires_image.png",
                              assay = "Spatial", slice = "slice1", filter.matrix = TRUE, 
                              to.upper = FALSE, image = NULL)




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
p1 <- DimPlot(CRC_HD, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(CRC_HD, label = TRUE, label.size = 3)

# p1+p2
p <- p1|p2
ggsave(filename = "Spatial_plot.pdf", p, wi = 14, he = 6)





## 与单细胞转录组数据整合进行联合分析，读入数据（该数据很大，1个G，同时需要翻墙，建议大家网络好时下载）
allen_reference <- readRDS("PATH_TO_LOCAL_FILE")
gc()
##直接对这个数据进行SCTransform提示问题，安装下面新的sctransform包，安装过程提示更新包最好更新，如出现提示某个包有问题用install.packages安装就好，缺啥补啥。
#remotes::install_github("ChristophH/sctransform@develop")##安装可能提示问题，可以试着去library下把之前的sctransform删掉

##对单细胞转录组数据进行SCTransform，RunPCA和RunUMAP
library(dplyr)
options(future.globals.maxSize = 10000 * 1024^2)  # Increase to 10GB, or adjust as necessary

allen_reference <- SCTransform(allen_reference, ncells = 100, verbose = FALSE) %>% RunPCA(verbose = FALSE) %>%RunUMAP(dims = 1:30)





saveRDS(allen_reference,'breast_allen_reference.rds')
##FindAnchors----
allen_reference=readRDS('cer_allen_reference.rds')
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

saveRDS(CRC_HD,'cer_CRC_HD.rds')





B cells       CD8 T cells Endothelial cells  Epithelial cells 
3                 1               200              2221 
Fibroblasts        Mast cells         Monocytes            Plasma 
1425                 6               274                39 



CRC_HD=readRDS('PATH_TO_LOCAL_FILE')
setwd("PATH_TO_PROJECT_ROOT")




table(CRC_HD$predicted.id)
cell='B cells'
gene='HLA-DQB1'


expr_mat <- FetchData(CRC_HD, vars = gene)  # 行：细胞，列：基因
CRC_HD <- AddMetaData(object = CRC_HD, metadata =expr_mat)
CRC_HD$cel=ifelse(CRC_HD$predicted.id==cell & CRC_HD[[gene]]>median(as.vector(CRC_HD[[gene]][,1]) ),paste0(gene," high ",cell),'Other cells')
CRC_HD$cel=ifelse(CRC_HD$predicted.id==cell & CRC_HD[[gene]]<=median(as.vector(CRC_HD[[gene]][,1]) ),paste0(gene," low ",cell),CRC_HD$cel)
table(CRC_HD$cel)
colours <- c(

  "#E2D200",  "#F2E8C6" , # 浅棕色
  "#A8D5BA", # 薄荷绿
  "#6CB9A6",  # 深紫色
  # 珊瑚橙
  # 玫瑰红
  "#55697D", # 蓝灰色
  "#C6D37C", # 柠檬绿
  #"#34688D", # 午夜蓝
  "#A8A095", # 浅灰棕 
  "#5AAE61",
  "#1B7837",
   "#D4A373"
)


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



pdf(paste0(gene,cell,'_cer_cel.pdf'),width = 14,height = 7)

p=SpatialPlot(CRC_HD, group.by = 'cel',pt.size.factor = 2,image.alpha = 0) & scale_fill_manual(values=colours)
library(ggplot2)
p_annotated=p + annotate("rect", xmin = 1100, ymin = 1200, xmax = 1500, ymax = 1600,  # 替换为实际坐标
             color = "red", fill = NA, size = 1, alpha = 0.5)  # size控制边框粗细


p1=SpatialFeaturePlot(d.all,features = "immunity_inhibition1", slot = "scale.data")+ 
  ggtitle('immunity_inhibition1')
p1_annotated=p1 + annotate("rect", xmin = 1100, ymin = 1200, xmax = 1500, ymax = 1600,  # 替换为实际坐标
              color = "red", fill = NA, size = 1, alpha = 0.5)  # size控制边框粗细
# 组合两个图（并排）
combined_plot <- p_annotated + p1_annotated  # 使用patchwork的+运算符（默认并排）

# 如果想垂直排列，用 /
# combined_plot <- p_annotated / p1_annotated

# 显示组合图
print(combined_plot)
dev.off()

















library(Seurat)
library(ggplot2)

# Generate the base plot with raster=TRUE
p <- SpatialDimPlot(CRC_HD, pt.size.factor = 1.5)  # Replace your_seurat_object; adjust other params as needed

# Add the rectangle (use size instead of linewidth)
p + geom_rect(xmin = 10, ymin = 20, xmax = 50, ymax = 60, 
              color = "red", fill = NA, size = 1)  # Adjust coordinates to your data's range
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

SpatialFeaturePlot(CRC_HD, features = "EMB", interactive = TRUE)
LinkedDimPlot(CRC_HD)
SpatialDimPlot(CRC_HD, interactive = TRUE)


library(ggplot2)
p + geom_rect(xmin = 10, ymin = 20, xmax = 50, ymax = 60,  # 替换为你的实际坐标范围
              color = "red", fill = NA, linewidth = 1)  # color为边框颜色，fill=NA表示透明填充

gene=c('IFITM3','FOXM1', 'FOXP3','EMB')
pdf('spa.gene.pdf',width = 14,height = 7)
SpatialFeaturePlot  (CRC_HD,features =gene,ncol = 3,image.alpha = 1,pt.size.factor = 2)
dev.off()




SpatialDimPlot(d.all, interactive = TRUE)

library(clusterProfiler)

# gmt 文件路径
gmt_file <- "PATH_TO_LOCAL_FILE"

# 读取 gmt
gmt_df <- read.gmt(gmt_file)
# 看一下结构
dput(unique(gmt_df$gene))



# 在图上用鼠标圈选
cells.use <- CellSelector(p)

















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
              'HLA-DQA2'),'FOXM1', 'FOXP3')
pdf('spa.gene.pdf',width = 14,height = 7)
SpatialFeaturePlot  (CRC_HD,features =gene,ncol = 3,image.alpha = 0,pt.size.factor = 2)
dev.off()

