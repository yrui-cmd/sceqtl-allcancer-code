library(dplyr)
library(Seurat)

library(Seurat)
library(tidyverse)
library(patchwork)


# Set the main directory where you want to store the patient folders
main_directory <- "PATH_TO_LOCAL_FILE"
setwd(main_directory)

# List of the file names (based on what you've extracted)
file_names <- as.vector(list.files(main_directory))

files_in_directory <- list.files(main_directory, full.names = TRUE)

# Create patient-specific folders and move files accordingly
for (file in files_in_directory) {
  # Extract the patient name from the filename (e.g., "Patient_5_35A4AL")
  patient_name <- gsub("_RNA.*", "", basename(file))
  
  # Create a folder for the patient (if it doesn't exist already)
  patient_folder <- file.path(main_directory, patient_name)
  if (!dir.exists(patient_folder)) {
    dir.create(patient_folder)
  }
  
  # Move the file to the corresponding patient folder
  file.rename(file, file.path(patient_folder, basename(file)))
}

# Check the new structure to ensure it's correct
list.dirs(main_directory, full.names = TRUE)




library(Seurat)

# Specify the directories for each sample (replace with your actual paths)
sample_paths <- list.dirs(path =main_directory,recursive = F,full.names = T )

# Create a list to store Seurat objects
seurat_list <- list()

# Loop through each sample, read it, and create a Seurat object
for (sample_path in sample_paths) {
  data <- Read10X(data.dir = sample_path)
  seurat_obj <- CreateSeuratObject(counts = data)
  suffix <- basename(sample_path)
  colnames(seurat_obj) <- paste0(colnames(seurat_obj), suffix)
  seurat_list[[sample_path]] <- seurat_obj
}

# Merge all Seurat objects into one (if needed)
combined_seurat <- Reduce(function(x, y) merge(x, y), seurat_list)


obj=combined_seurat

names(obj@assays$RNA@layers)


dir.create('PATH_TO_LOCAL_FILE')
setwd("PATH_TO_PROJECT_ROOT")

obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.rp"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
obj[["percent.hb"]] <- PercentageFeatureSet(obj, pattern = "^HB[^(P)]")

head(obj@meta.data, 3)

obj$patient=unlist(lapply(colnames(obj),function(x){
  y=strsplit(x,split = "-")[[1]][2]
  return(y)
}))
pdf("vlnplot.preclean.pdf",width = 20,height = 20)

VlnPlot(obj, 
        features = c("nFeature_RNA",
                     "nCount_RNA", 
                     "percent.mt",
                     "percent.rp",
                     "percent.hb"),
        ncol = 3,pt.size = 0.1, group.by = "patient")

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
        ncol = 3,pt.size = 0.1, group.by = "patient")

dev.off()

library(harmony)
o <- NormalizeData(obj1)
o <- FindVariableFeatures(o, nfeatures = 3000)
o <- ScaleData(o, features = VariableFeatures(o), verbose = FALSE)
o <- RunPCA(o, features = VariableFeatures(o), npcs = 50, verbose = FALSE)

pdf("ElbowPlot.pdf",width = 20,height = 20)
ElbowPlot(o,ndims =100)
dev.off()
# harmony去批次
o<-RunHarmony(o,group.by.vars="patient",dims=1:50)#





o <- FindNeighbors(o, reduction = "harmony", dims = 1:50)
o <- FindClusters(o, resolution = c(0.5,0.9,1.5))  # 可试 0.4–1.2

o <- RunUMAP(o, reduction = "harmony", dims = 1:50)
o <- RunTSNE(o, reduction = "harmony", dims = 1:50)
# Save the object 'o' to an RData file
save(o, file = "o_object.RData")


load(file = "PATH_TO_LOCAL_FILE")
library(SCpubr)


setwd("PATH_TO_PROJECT_ROOT")
#整个颜色
colours <- c(
  "#F2E8C6", # 米白色
  "#D4A373", # 浅棕色
  "#A8D5BA", # 薄荷绿
  "#6CB9A6", # 海洋蓝
  "#8963BA", # 深紫色
  "#FF9A76", # 珊瑚橙
  "#EC407A", # 玫瑰红
  "#55697D", # 蓝灰色
  "#C6D37C", # 柠檬绿
  "#34688D" # 午夜蓝
  #"#A8A095" # 浅灰棕
)

color_plot <- rep(colours,5)
names(color_plot)<-unique(Idents(o))




Idents(o)=o$RNA_snn_res.0.5
p.umap1.5=do_DimPlot(o,pt.size=0.1,reduction = "umap",colors.use = color_plot,label=T,label.size = 2)
ggsave("UMAP_1.5.pdf", p.umap1.5, width = 7, height = 6, dpi = 200)



o[['RNA']]<-JoinLayers(o[['RNA']])





library(Seurat)
library(ggplot2)

cell_markers <- list(
  "Epithelial"      = c('EPCAM', 'KRT8', 'KRT18', 'KRT19', 'KRT5', 'KRT14')
)


obj_test <- o
  
try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave( "Epithelial_dotplot.pdf",
          plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)


cell_markers <- list(
  "B cells/pla"      = c('IGHG1','CD19', 'CD20','MS4A1', 'CD79A', 'CD79B', 'PAX5')
)



  
try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave( "B.cells_dotplot.pdf",
          plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)


cell_markers <- list(
  "Endothelial cells"      = c('PECAM1','CD31', 'VWF', 'CD34', 'KDR','VEGFR2', 'ENG','CD105')
)



  
try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave("Endothelial.cells_dotplot.pdf",
         plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)



cell_markers <- list(
  "Fibroblasts"      = c('VIM', 'FAP', 'PDGFRA', 'COL1A1', 'DCN', 'ACTA2','α-SMA')
)



  
try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave("Fibroblasts_dotplot.pdf",
         plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)


cell_markers <- list(
  "T/NK"      = c('CD3D', 'CD3E', 'KLRD1','KLRC1','CD2', 'CD4', 'CD8A', 'CD8B', 'TRAC')
)



  
try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave( "T|NK_dotplot.pdf",
          plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)





cell_markers <- list(
  "Myeloid cells"      = c('CD14', 'CD68', 'LYZ', 'ITGAM','CD11b', 'MPO', 'FCGR3A','CD16')
)



  
try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave("Myeloid_dotplot.pdf",
         plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)


#PMCID：PMC11895268

cell_markers <- list(
  "mast cells"      = c('KIT','TPSAB1','TPSB2')
)




try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave("mast_dotplot.pdf",
         plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)
















cell_markers <- list(
  "cells"      = c('PTPRC', 'CD3D','CD8A', 'CD4', 'NKG7','NCAM1', 'FCGR3A','FGFBP2','CD79A','MS4A1', 'RGS13','IGHG1','CSF1R','CD14',"IL3RA",'TPSAB1')
)




try({
  ppd <- DotPlot(obj_test, features = cell_markers, cols = "RdYlBu") + RotatedAxis()
  ggsave("cell_dotplot.pdf",
         plot = ppd, width = 15, height = 15, dpi = 300)
}, silent = TRUE)















#Epithelial cells
#1,4,5,10,12,13,17,18,19,20,21,22,23


#Myeloid cells
#7



#T cells & NK cells
#2



#Fibroblasts
#0,6,8,14,16



#B cell & Plasma cell
#11




#Endothelial cells
#3,15


#Unknown
#9

writeLines(paste0(0:19,","))

celltype = read.table("ann.txt",header = F,sep = ",") #自己照着DotPlot图填的
celltype

new.cluster.ids <- celltype$V2
names(new.cluster.ids) <- celltype$V1
seu.obj <- RenameIdents(o, new.cluster.ids)
table(Idents(seu.obj))
seu.obj$celltype=Idents(seu.obj)









save(seu.obj,file = "PATH_TO_LOCAL_FILE")




allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#8B4513","#1E90FF","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#FF6347","#800080","#A0522D","#EE82EE","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0"
            ,"#6A5ACD","#9932CC","#8B008B","#DEB887")





pdf("Celltype Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='celltype',
                label.size = 0.5,pt.size = 1,
                cols = allcolour,raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "Celltype Umap")
print(plot1)
dev.off()




pdf("Patient Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='patient',
                label.size = 0.5,pt.size = 1,
                cols = allcolour,raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "patient Umap")
print(plot1)
dev.off()



pdf("Clusters Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='RNA_snn_res.0.5',
                label.size = 0.5,pt.size = 1,
                cols = allcolour,raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "Clusters Umap")
print(plot1)
dev.off()



pdf("gene.dot.pdf", width = 10, height =10)
library(scCustomize)
gene.dot <- Clustered_DotPlot(seurat_object = seu.obj, 
                              colors_use_exp = BlueAndRed(),
                              print_exp_quantiles = F,
                              features = c('CD3D', 'CD2', 'TRAC', 'NKG7','CD79A','CD79B','IGHG1','MS4A1',
                                           'PECAM1','VWF','KDR','ENG', 'EPCAM', 'KRT19',
                                           'KRT5',
                                           'KRT14', 'FAP',
                                           'COL1A1',
                                           'DCN',
                                           'ACTA2', 'KIT',
                                           'TPSAB1',
                                           'TPSB2', 'CD14',
                                           'CD68',
                                           'LYZ',
                                       
                                           'FCGR3A'
                                           ),
                              cluster_ident = F)

gene.dot + coord_flip()

dev.off()



####feture plot
library(Seurat)
library(patchwork)
library(ggplot2)

# 定义新的基因列表，选择具有更高特异性的标记基因
g <- c('CD3D', 'NKG7','CD79A','IGHG1',
     'KDR', 'EPCAM',
       
       'COL1A1',
       'TPSAB1',
       'CD68'
)

# 生成一个存储多个 ggplot 对象的列表
p_merge <- list()

# 循环绘制每个基因的图
for (i in 1:length(g)) {
  # 打印当前基因
  print(g[i])
  
  # 画图
  p_merge[[i]] <- FeaturePlot(seu.obj, features = g[i], order = TRUE, pt.size = 0.1) +
    scale_color_gradientn(
      colors = c( "#f9dbb4", "#f1b782", "#e67c54", "#d13f2d", "#a2292d", "#7c2124"),
      limits = c(0, 4),
      name = "Expression"# 所有图表使用相同的图例名称
    ) +
    theme_void() +
    labs(title = g[i]) +  # 添加基因名作为标题
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      plot.background = element_blank(),
      legend.position = "none"# 每个单独图表不显示图例
    )
}

# 创建一个单独的图例
legend_plot <- FeaturePlot(seu.obj, features = g[1], order = TRUE) +
  scale_color_gradientn(
    colors = c( "#f9dbb4", "#f1b782", "#e67c54", "#d13f2d", "#a2292d", "#7c2124"),
    limits = c(0, 4),
    name = "Expression"
  ) +
  theme(legend.position = "right")

# 提取图例
legend <- cowplot::get_legend(legend_plot)

# 使用 patchwork 的 wrap_plots() 函数组合图表
plot_grid <- wrap_plots(p_merge, ncol = 3)  # 3x3 布局

# 添加图例到网格
combined_plot <- cowplot::plot_grid(
  plot_grid, 
  legend,
  rel_widths = c(1, 0.2)
)
pdf("feature.pdf", width = 10, height =10)
# 显示合并后的图
combined_plot
dev.off()





















###加载R包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(qs)
library(ggpubr)
library(ggplot2)
load("PATH_TO_LOCAL_FILE")


scRNA0=subset(seu.obj,celltype %in% c('T cells & NK cells','B cell & Plasma cell','Myeloid cells'))



###有批次：



library(harmony)
###对数据进行NormalizeData、找高变基因、ScaleData、和PCA分析
af_Mac_seu <- NormalizeData(scRNA0) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
system.time({af_Mac_seu <- RunHarmony(af_Mac_seu, group.by.vars = "patient")})
###一定要指定harmony
af_Mac_seu <- FindNeighbors(af_Mac_seu, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 1.8)
af_Mac_seu <- RunUMAP(af_Mac_seu, reduction = "harmony", dims = 1:30)
# af_Mac_seu <- RunTSNE(af_Mac_seu, dims = 1:10)# 指定harmony





af_Mac_seu[['RNA']]<-JoinLayers(af_Mac_seu[['RNA']])


library(SCpubr)
#整个颜色
colours <- c(
  "#F2E8C6", # 米白色
  "#D4A373", # 浅棕色
  "#A8D5BA", # 薄荷绿
  "#6CB9A6", # 海洋蓝
  "#8963BA", # 深紫色
  "#FF9A76", # 珊瑚橙
  "#EC407A", # 玫瑰红
  "#55697D", # 蓝灰色
  "#C6D37C", # 柠檬绿
  "#34688D" # 午夜蓝
  #"#A8A095" # 浅灰棕
)

color_plot <- c(rep(colours,3))
names(color_plot)<-unique(Idents(af_Mac_seu))




p.umap1.5=do_DimPlot(af_Mac_seu,pt.size=0.1,reduction = "umap",colors.use = color_plot,label=T,label.size = 2)
ggsave("UMAP_sub.pdf", p.umap1.5, width = 7, height = 6, dpi = 200)




library(Seurat)
library(ggplot2)

genes <- unique(c(  'PTPRC', 'CD3D','CD8A','CD8B', 'CD4', 'NKG7','NCAM1', 'FCGR3A','FGFBP2','CD79A','MS4A1', 'RGS13','IGHG1','CSF1R','CD14',"IL3RA",'TPSAB1','GP9', 'TREML1', 'TUBB1', 'PPBP', 'PF4',   'DNASE1L3', 'CLEC4C', 'LILRA4', 'BATF3', 'MS4A4A', 
'CLEC4E', 'CD14', 'S100A12', 'VCAN', 'S100A9', 'LYZ', 
  'S100A8',  'IGHA2', 'TNFRSF13B', 'IGHG1', 
  'IGHA1', 'IGLC3', 'FCER2', 'IGLC2', 'PAX5', 'IGHD', 
  'IL2RB', 'KLRC3', 'TRDC', 'KLRF1', 'TRGC2',
  'CD8A', 'TRAT1', 'CCR7', 'CD27', 'LEF1', 'CD3D','MS4A6A',"AIF1"
))


#genes <- unique(c('CD3D', 'CD2', 'NKG7'))







pdf("sub_CD4_T.pdf", width = 10, height =10)
library(scCustomize)
gene.dot <- Clustered_DotPlot(seurat_object = af_Mac_seu, 
                              colors_use_exp = BlueAndRed(),
                              print_exp_quantiles = F,
                              features = genes,
                              cluster_ident = F)

gene.dot + coord_flip()

dev.off()



#NK cells:11,21

##CD8 T cells 0,2, 3,4，5，9，26,25

##CD4 T cells:18,15,6,


#Plasma ：20，13，


#B cells：17，8




#Monocytes 23，27，28，29，24,22，16，19，14，12，10，7，1





writeLines(paste0(0:29,","))

celltype = read.table("ann.txt",header = F,sep = ",") #自己照着DotPlot图填的
celltype

new.cluster.ids <- celltype$V2
names(new.cluster.ids) <- celltype$V1
seu.obj <- RenameIdents(af_Mac_seu, new.cluster.ids)
table(Idents(seu.obj))
seu.obj$subcelltype=Idents(seu.obj)









save(seu.obj,file = "annotation_sub.Rdata")




allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#8B4513","#1E90FF","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#FF6347","#800080","#A0522D","#EE82EE","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0"
            ,"#6A5ACD","#9932CC","#8B008B","#DEB887")





pdf("subCelltype Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='subcelltype',
                label.size = 0.5,pt.size = 1,
                cols = allcolour,raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "Celltype Umap")
print(plot1)
dev.off()




pdf("subPatient Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='patient',
                label.size = 0.5,pt.size = 1,
                cols = allcolour,raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "patient Umap")
print(plot1)
dev.off()



pdf("subClusters Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='RNA_snn_res.1.8',
                label.size = 0.5,pt.size = 1,
                cols = allcolour,raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "Clusters Umap")
print(plot1)
dev.off()


load("annotation_sub.Rdata")
# 直接通过指定细胞群体类别来更新数据
Idents(seu.obj) <- factor(Idents(seu.obj), levels = c("Monocytes", "Plasma", "B cells", "CD8 T cells", "CD4 T cells", "NK cells"))


pdf("subgene.dot.pdf", width = 5, height =5)
library(scCustomize)
gene.dot <- Clustered_DotPlot(seurat_object = seu.obj, 
                              colors_use_exp = BlueAndRed(),
                              print_exp_quantiles = F,
                              features =c('TNFRSF13B',
                                          'MS4A1',
                                          'CD8A',
                                          'CD8B',
                                          'LYZ',
                                          
                                          'MS4A4A',
                                          'S100A9','IGHG1',
                                          'MZB1','CD4',
                                          'CD27',
                                          'LEF1','FGFBP2',
                                          'KLRF1' ,
                                          'TRDC'
                              ) ,
                              cluster_ident = F)

gene.dot + coord_flip()

dev.off()




####feture plot
library(Seurat)
library(patchwork)
library(ggplot2)

# 定义新的基因列表，选择具有更高特异性的标记基因
g <- c('CD8B','CD8A','FGFBP2','KLRF1','CD27','CD4','MS4A1','MZB1','MS4A4A'
)

# 生成一个存储多个 ggplot 对象的列表
p_merge <- list()

# 循环绘制每个基因的图
for (i in 1:length(g)) {
  # 打印当前基因
  print(g[i])
  
  # 画图
  p_merge[[i]] <- FeaturePlot(seu.obj, features = g[i], order = TRUE, pt.size = 0.1) +
    scale_color_gradientn(
      colors = c( "#f9dbb4",  "#f1b782", "#e67c54", "#d13f2d", "#a2292d", "#7c2124"),
      limits = c(0, 6),
      name = "Expression"# 所有图表使用相同的图例名称
    ) +
    theme_void() +
    labs(title = g[i]) +  # 添加基因名作为标题
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      plot.background = element_blank(),
      legend.position = "none"# 每个单独图表不显示图例
    )
}

# 创建一个单独的图例
legend_plot <- FeaturePlot(seu.obj, features = g[1], order = TRUE) +
  scale_color_gradientn(
    colors = c( "#f9dbb4", "#f1b782", "#e67c54", "#d13f2d", "#a2292d", "#7c2124"),
    limits = c(0, 6),
    name = "Expression"
  ) +
  theme(legend.position = "right")

# 提取图例
legend <- cowplot::get_legend(legend_plot)

# 使用 patchwork 的 wrap_plots() 函数组合图表
plot_grid <- wrap_plots(p_merge, ncol = 3)  # 3x3 布局

# 添加图例到网格
combined_plot <- cowplot::plot_grid(
  plot_grid, 
  legend,
  rel_widths = c(1, 0.2)
)
pdf("subfeature.pdf", width = 7, height =7)
# 显示合并后的图
combined_plot
dev.off()

















bb=seu.obj@meta.data[,c('subcelltype','patient')]

load('PATH_TO_LOCAL_FILE')
bb$cell=as.vector(rownames(bb))
bb=bb[,c('cell','subcelltype')]

cc=seu.obj@meta.data[,c('celltype','patient')]
cc$cell=as.vector(rownames(cc)) 

cc=merge(cc,bb,by='cell',all.x=T)
cc$subcelltype=as.vector(cc$subcelltype)
cc$celltype=as.vector(cc$celltype)
cc$subcelltype=  ifelse(is.na(cc$subcelltype),cc$celltype,cc$subcelltype)
rownames(cc)=cc$cell
seu.obj1=seu.obj




# 将新的元数据添加到 Seurat 对象
seu.obj1 <- AddMetaData(seu.obj1, metadata = cc)




Idents(seu.obj1)=seu.obj1$subcelltype


colours <- c(
  "#F2E8C6", # 米白色
  "#D4A373", # 浅棕色
  "#A8D5BA", # 薄荷绿
  #"#6CB9A6", # 海洋蓝
  "#8963BA", # 深紫色
  "#FF9A76", # 珊瑚橙
  "#EC407A", # 玫瑰红
  "#55697D", # 蓝灰色
  "#C6D37C", # 柠檬绿
  "#34688D", # 午夜蓝
  "#A8A095" # 浅灰棕
)


pdf("allCelltype Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj1, reduction = "umap", group.by='subcelltype',
                label.size = 5,pt.size = 1,
                cols = colours,raster.dpi=c(1024,1024),label = T)+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "Celltype Umap")
print(plot1)
dev.off()







seu.obj1$grou=ifelse(seu.obj1$patient %in%  c('1GSM7789986_Patient_1_49758L',
 '1GSM7789988_Patient_2_49CFCL',  '1GSM7789990_Patient_3_4AF75L' ,  '1GSM7789992_Patient_4_4B146L' 
) ,'Normal','BC')

seu.obj1$grou=paste0(seu.obj1$grou,"_",seu.obj1$subcelltype)
custom_levels <- c( "BC_B cells", "Normal_B cells","BC_CD4 T cells", "Normal_CD4 T cells",  "BC_CD8 T cells", "Normal_CD8 T cells", 
  "BC_Endothelial cells",  "Normal_Endothelial cells", "BC_Epithelial cells", "Normal_Epithelial cells",  "BC_Fibroblasts",  "Normal_Fibroblasts", 
  "BC_Mast cells","Normal_Mast cells", "BC_Monocytes",  "Normal_Monocytes",  "BC_NK cells", "Normal_NK cells", 
  "BC_Plasma", 
  "Normal_Plasma")

# 设置因子水平顺序
seu.obj1$grou <- factor(seu.obj1$grou, levels = custom_levels)




Idents(seu.obj1)=seu.obj1$grou
pdf("aimgene.dot.pdf", width = 10, height =10)

DotPlot(seu.obj1, features = c('FIBP',
                           'MAFF',
                           'EMB',
                           'LSMD1',
                           'CTSW',
                           
                           'POU5F1',
                           'IFITM3'
) ,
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
  scale_size_continuous(range = c(2, 8))

dev.off()











# 加载必要的R包
library(Seurat)
library(dplyr)
library(ggplot2)
library(EnhancedVolcano)
seu.obj1$grou=ifelse(seu.obj1$patient %in%  c('1GSM7789986_Patient_1_49758L',
                                              '1GSM7789988_Patient_2_49CFCL',  '1GSM7789990_Patient_3_4AF75L' ,  '1GSM7789992_Patient_4_4B146L' 
) ,'Normal','BC')
# 加载处理好的Seurat对象
seurat_obj <- seu.obj1

# 查看数据结构
print(table(seurat_obj$subcelltype, seurat_obj$grou))

cell_types_of_interest <- unique(seurat_obj$subcelltype)  # 这里仅分析acinar，可扩展到其他类型
# 确保 `subcelltype` 是因子类型，并且设置因子水平顺序
seurat_obj$subcelltype <- factor(seurat_obj$subcelltype, levels = unique(seurat_obj$subcelltype))

# 检查因子水平
levels(seurat_obj$subcelltype)

# 设置分组变量和比较组
group_var <- "grou"  # 元数据中的分组变量名
ident.1 <- "BC"  # 处理组名称
ident.2 <- "Normal"    # 对照组名称

# 设置差异分析参数
min.pct <- 0.01  # 至少在一个组中有10%的细胞表达
logfc.threshold <- 0.25  # 对数倍变化阈值
test.use <- "wilcox"  # 使用Wilcoxon秩和检验
# 创建结果存储列表
deg_results <- list()

for (cell_types_of_intere in cell_types_of_interest){
  Fibroblast <- subset(seurat_obj, subcelltype == cell_types_of_intere)
  print(cell_types_of_intere)
  diff_Fibroblast <- Seurat::FindMarkers(Fibroblast,
                                 group.by = group_var,
                                 ident.1 = ident.1,
                                 ident.2 = ident.2,
                                 min.pct = min.pct,
                                 logfc.threshold = logfc.threshold,
                                 test.use = test.use)   
  diff_Fibroblast$cell=cell_types_of_intere
  diff_Fibroblast$gene=rownames(diff_Fibroblast)
  deg_results[[cell_types_of_intere]]=diff_Fibroblast
  
}

  


library(data.table)
deg_results1=rbindlist (deg_results)
fwrite(deg_results1,'breast_bcvsnomal.csv')




####

Idents(seurat_obj)=seurat_obj$subcelltype
af.markers <- FindAllMarkers(seurat_obj, min.pct = 0.01, logfc.threshold = 0.25)
all.markers =af.markers %>% dplyr::select(gene, everything())

write.csv(all.markers,"clunster.markers.csv")









#观察的基因
genes=read.csv('PATH_TO_LOCAL_FILE')
genes <- unlist(genes)  # 将所有列数据合并为一个向量
genes=unique(na.omit(as.vector(genes)))
genes=c(genes,'FIBP','MAFF','EMB','LSMD1','CTSW','POU5F1','IFITM3 ')



table(seurat_obj$subcelltype)
#观察的细胞

###敲低的基因
gene1='FIBP'
seu.obj1=seurat_obj

library(dplyr)
library(Seurat)
library(scTenifoldKnk)
library(ggplot2)
library(ggrepel) 

countMatrix <- GetAssayData(seu.obj1, slot = "counts")
countMatrix=countMatrix[rownames(countMatrix) %in% genes,]
nrow(countMatrix)
ncol(countMatrix)




  
result <- scTenifoldKnk(countMatrix = countMatrix, 
                          gKO = gene1, #需要敲除的基因
                          qc = TRUE,#是否进行QC
                          qc_mtThreshold = 0.1,#mt阈值
                          qc_minLSize = 1000,#文库阈值(细胞测到的基因总数)
                          nc_nNet = 10, #子网络数量
                          nc_nCells = 500, #每个网络中随机抽取的细胞数
                          nc_nComp = 3 #PCA 的主成分数量
  )



top_genes <- result$diffRegulation[order(-result$diffRegulation$FC), ][result$diffRegulation[order(-result$diffRegulation$FC), ]$p.adj<0.05,]

pdf(paste0(gene1,'_top_KO.pdf'),10,10)
ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='steelblue') +
  coord_flip() +
  labs(title="Differentially Regulated Genes",
       x="Gene", y="FC") +
  theme_minimal()
dev.off()


df <- result$diffRegulation
df$log_pval <- -log10(df$p.adj)
label_genes <- subset(df, abs(Z) > 2 & p.adj < 0.05)

pdf(paste0(gene1,'_Z_KO.pdf'),10,10)
ggplot(df, aes(x=Z, y=log_pval)) +
  geom_point(alpha=0.5) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="#b2182b") +
  geom_vline(xintercept=c(2), linetype="dashed", color="#2166ac") +
  geom_text_repel(data=label_genes, aes(label=gene),
                  size=3, max.overlaps=50) +
  labs(title="Z vs -log10(p-value)",
       x="Z-score", y="-log10(p-value)") +
  theme_classic()

dev.off()






fwrite(result$diffRegulation,paste0(gene1,'_Z_KO.csv'))




library(Seurat)
library(ggplot2)
library(viridis)
seu.obj1=readRDS('PATH_TO_LOCAL_FILE')
Idents(seu.obj1)=seu.obj1$subcelltype
pdf("PATH_TO_LOCAL_FILE", width = 10, height =10)
library(scCustomize)
DotPlot(seu.obj1, features = c('FIBP',
                               'MAFF',
                               'EMB',
                               'LSMD1',
                               'CTSW',
                               
                               'POU5F1',
                               'IFITM3'
) ,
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





saveRDS(seu.obj1,'all_anno_seu.obj1.RDS')














