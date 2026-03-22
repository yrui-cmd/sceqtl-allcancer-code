library(dplyr)
library(Seurat)

library(Seurat)
library(tidyverse)
library(patchwork)


# Set the main directory where you want to store the patient folders
main_directory <- "PATH_TO_LOCAL_FILE"
setwd(main_directory)
library(Seurat)
# 读取每个样本的 10x 数据
load("exprmatrix.rda")


colnames(exprmatrix@meta.data)
# 读取每个样本的 10x 数据
load("metadata.rda")
seurat_pt <- CreateSeuratObject(counts = exprmatrix, meta.data =metadata )
seurat_pt=subset(seurat_pt,tissue %in% c('Colon_T'))
table(metadata$tissue,metadata$main_cell_type)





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
o <- NormalizeData(obj1)
o <- FindVariableFeatures(o, nfeatures = 3000)
o <- ScaleData(o, features = VariableFeatures(o), verbose = FALSE)
o <- RunPCA(o, features = VariableFeatures(o), npcs = 50, verbose = FALSE)

pdf("ElbowPlot.pdf",width = 20,height = 20)
ElbowPlot(o,ndims =100)
dev.off()


# harmony去批次
o<-RunHarmony(o,group.by.vars="orig.ident",dims=1:20)#
o <- FindNeighbors(o, reduction = "harmony", dims = 1:20)
o <- FindClusters(o, resolution = c(1))  # 可试 0.4–1.2

af_Mac_seu <- RunUMAP(o, reduction = "harmony", dims = 1:20)
save(o, file = "o_object.RData")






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

color_plot <- c(rep(colours,2),"#A8A095",  "#FF9A76", # 珊瑚橙
                "#EC407A", # 玫瑰红
                "#55697D", # 蓝灰色
                "#C6D37C", # 柠檬绿
                "#34688D","#F2E8C6", # 米白色
                "#D4A373")
names(color_plot)<-unique(Idents(af_Mac_seu))




p.umap1.5=do_DimPlot(af_Mac_seu,pt.size=0.1,reduction = "umap",colors.use = color_plot,label=T,label.size = 2)
ggsave("UMAP_sub.pdf", p.umap1.5, width = 7, height = 6, dpi = 200)



library(Seurat)
library(ggplot2)

genes <- unique(c('PTPRC', 'CD3D','CD8A','CD8B', 'CD4', 'NKG7','NCAM1', 'FCGR3A','FGFBP2','CD79A','MS4A1', 'RGS13','IGHG1', 'CSF1R','CD14',"IL3RA",
                  'TUBB1', 'PPBP', 'PF4',   'DNASE1L3', 'CLEC4C', 'LILRA4', 'BATF3', 'MS4A4A', 
                  'CLEC4E','TPSAB1', 'TREML1', 
                  'CD14', 'S100A12',  'VCAN', 'S100A9', 'LYZ', 
                  'S100A8',  'IGHA2', 'TNFRSF13B', 'IGHG1', 
                  'IGHA1', 'IGLC3', 'FCER2', 'IGLC2', 'PAX5', 'IGHD', 
                  'IL2RB', 'KLRC3', 'TRDC', 'KLRF1', 'TRGC2',
                  'CD8A', 'TRAT1', 'CCR7', 'CD27', 'LEF1', 'CD3D','MS4A6A',"AIF1"
           
                  ,'TNFRSF4',
        
                  'TNFRSF18'
                  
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
'PTPRC', 'CD3D','CD8A','CD8B', 'CD4', 'NKG7','NCAM1', 
'FCGR3A','FGFBP2','CD79A','MS4A1', 'RGS13','IGHG1', 
'CSF1R','CD14',"IL3RA",
'TUBB1', 'PPBP', 'PF4',   'DNASE1L3', 'CLEC4C', 
'LILRA4', 'BATF3', 'MS4A4A', 
'CLEC4E','TPSAB1', 'TREML1', 


#NK cells:12 
KLRC3
KLRF1

##CD8 T cells :3,5
CD8B
CD8A 

##CD4 T cells:13,0,1,2

TNFRSF18
TNFRSF4
#Plasma ：8,4
IGHG1
IGHA1
IGHA2
#B cells：6,7

MS4A1
TNFRSF13B
PAX5

#Monocytes : 9,10,11
LYZ
AIF1
MS4A4A



writeLines(paste0(0:13,","))

celltype = read.table("ann.txt",header = F,sep = ",") #自己照着DotPlot图填的
celltype

new.cluster.ids <- celltype$V2
names(new.cluster.ids) <- celltype$V1
seu.obj <- RenameIdents(af_Mac_seu, new.cluster.ids)
table(Idents(seu.obj))
seu.obj$subcelltype=Idents(seu.obj)

table(seu.obj$subcelltype,seu.obj$main_cell_type)







save(seu.obj,file = "annotation_sub.Rdata")


load( "annotation_sub.Rdata")

allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#98FB98","#DEB887","#8B4513","#1E90FF","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#FF6347","#800080","#A0522D","#EE82EE","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0"
            ,"#6A5ACD","#9932CC","#8B008B","#9370DB")





pdf("subCelltype Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='subcelltype',
                label.size = 0.5,pt.size = 1,
                cols = allcolour,raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "Celltype Umap")
print(plot1)
dev.off()






pdf("subClusters Umap.pdf", width = 10, height =10)
plot1 = DimPlot(seu.obj, reduction = "umap", group.by='RNA_snn_res.1',
                label.size = 0.5,pt.size = 1,
                cols = rep(allcolour,3),raster.dpi=c(1024,1024))+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        legend.position = "right")+
  labs(title = "Clusters Umap")
print(plot1)
dev.off()




pdf("subgene.dot.pdf", width = 5, height =5)
library(scCustomize)
gene.dot <- Clustered_DotPlot(seurat_object = seu.obj, 
                              colors_use_exp = BlueAndRed(),
                              print_exp_quantiles = F,
                              features =c(
                                'KLRC3',
                                'KLRF1',
                                
                                'CD8B',
                                'CD8A' ,
                                
                                
                                'TNFRSF18',
                                'TNFRSF4',
                                'IGHG1',
                                'IGHA1',
                                'IGHA2',
                                
                                'MS4A1',
                                'TNFRSF13B',
                                'PAX5',
                                'LYZ',
                                'AIF1',
                                'MS4A4A'
                              ) ,
                              cluster_ident = F)

gene.dot + coord_flip()

dev.off()



####feture plot
library(Seurat)
library(patchwork)
library(ggplot2)

# 定义新的基因列表，选择具有更高特异性的标记基因
g <- c('AIF1',
       'IGHG1',
       'IGHA1' , 'MS4A1',
       'TNFRSF13B','KLRC3',
       'KLRF1',
       'CD8A',
       'TNFRSF4')

# 生成一个存储多个 ggplot 对象的列表
p_merge <- list()

# 循环绘制每个基因的图
for (i in 1:length(g)) {
  # 打印当前基因
  print(g[i])
  
  # 画图
  p_merge[[i]] <- FeaturePlot(seu.obj, features = g[i], order = TRUE, pt.size =0.8) +
    scale_color_gradientn(
      colors = c( "#f9dbb4",  "#d13f2d", "#a2292d", "#7c2124"),
      limits = c(0, 15),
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
    limits = c(0, 15),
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













seu.obj1=seu.obj


Idents(seu.obj1)=seu.obj1$subcelltype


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
  "#34688D", # 午夜蓝
  "#A8A095","#b2182b" # 浅灰棕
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







seu.obj1$grou=seu.obj1$subcelltype





Idents(seu.obj1)=seu.obj1$grou
pdf("aimgene.dot.pdf", width = 10, height =10)
library(scCustomize)
gene.dot <- Clustered_DotPlot(seurat_object = seu.obj1, 
                              colors_use_exp = BlueAndRed(),
                              print_exp_quantiles = F,
                              features =c('FADS1','TMEM258','KB−226F1.1',
                                          'TIMM10'
                                          
                              ) ,
                              cluster_ident = F)

gene.dot + coord_flip()

dev.off()




allen_reference <- seu.obj1
gc()
##直接对这个数据进行SCTransform提示问题，安装下面新的sctransform包，安装过程提示更新包最好更新，如出现提示某个包有问题用install.packages安装就好，缺啥补啥。
#remotes::install_github("ChristophH/sctransform@develop")##安装可能提示问题，可以试着去library下把之前的sctransform删掉

##对单细胞转录组数据进行SCTransform，RunPCA和RunUMAP
library(dplyr)
options(future.globals.maxSize = 10000 * 1024^2)  # Increase to 10GB, or adjust as necessary

allen_reference <- SCTransform(allen_reference, ncells = 100, verbose = FALSE) %>% RunPCA(verbose = FALSE) %>%RunUMAP(dims = 1:30)





saveRDS(allen_reference,'cr_allen_reference.rds')



















# 加载必要的R包
library(Seurat)
library(dplyr)
library(ggplot2)
library(EnhancedVolcano)



####

Idents(seu.obj1)=seu.obj1$subcelltype
af.markers <- FindAllMarkers(seu.obj1, min.pct = 0.01, logfc.threshold = 0.25)
all.markers =af.markers %>% dplyr::select(gene, everything())

write.csv(all.markers,"clunster.markers.csv")









#观察的基因
genes=read.csv('PATH_TO_LOCAL_FILE')
genes <- unlist(genes)  # 将所有列数据合并为一个向量
genes=unique(na.omit(as.vector(genes)))
genes=c(genes,c('FADS1','TMEM258','KB−226F1.1',
                'TIMM10'
                
) )



table(seu.obj1$subcelltype)
#观察的细胞

###敲低的基因
gene1='TIMM10'
seu.obj1=seu.obj1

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






Idents(seu.obj1)=seu.obj1$subcelltype
pdf("aimgene1.dot.pdf", width = 10, height =10)
library(scCustomize)
gene.dot <- Clustered_DotPlot(seurat_object = seu.obj1, 
                              colors_use_exp = BlueAndRed(),
                              print_exp_quantiles = F,
                              features =c('FADS1','TMEM258','KB−226F1.1',
                                          'TIMM10'
                                          
                              ),
                              cluster_ident = F)

gene.dot + coord_flip()

dev.off()





saveRDS(seu.obj1,'all_anno_seu.obj1.RDS')

