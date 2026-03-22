library(data.table)
cv=lapply(list.files('PATH_TO_LOCAL_FILE',pattern ='_rg_results.csv',full.names = T ), function(x){
  vm=fread(x)
  vm$id=basename(x)
  return(vm)
})
cv=rbindlist(cv,fill=TRUE)
cv$id=sub('_buildGRCh37.tsv.gz_BREAST_rg_results.csv','',cv$id)
setwd("PATH_TO_PROJECT_ROOT")

cankao=fread('PATH_TO_LOCAL_FILE')
cankao$phenocode=cankao$accessionId

cv=merge(cv,cankao,by.x='id',by.y = 'phenocode')
cv=cv[!is.na(cv$rg),]
cv=cv[,c('id','reportedTrait', 'trait2'      ,    'rg' ,    'rg_se'    ,     'rg_p')]
cv=cv[cv$rg<=1 & cv$rg>=-1,]
cv$fdr=p.adjust(cv$rg_p,method = 'BH')
fwrite(cv,'火山图.csv')
###加载包###
cv=fread('BREAST_LDSC.csv')

cv=cv[!cv$exclude,]
library(ggplot2)
library(ggrepel)
library(openxlsx)
library(data.table)

all=fread('PATH_TO_LOCAL_FILE')
all=all[all$id %in% cv$id,]



all$beta=ifelse(is.na(all$`Inverse variance weighted_BETA`),all$`Wald ratio_BETA`,all$`Inverse variance weighted_BETA`)
all$se=ifelse(is.na(all$`Inverse variance weighted_SE`),all$`Wald ratio_SE`,all$`Inverse variance weighted_SE`)
all$category='Breast cancer'
all1=all[,c('category','reportedTrait', 'exp.file'      ,    'beta' ,    'se'    ,     'p')]












cv1=fread('lung_LDSC.csv')

cv1=cv1[!cv1$exclude,]


library(ggplot2)
library(ggrepel)
library(openxlsx)
library(data.table)

all=fread('PATH_TO_LOCAL_FILE')
all=all[all$id %in% cv1$id,]



all$beta=ifelse(is.na(all$`Inverse variance weighted_BETA`),all$`Wald ratio_BETA`,all$`Inverse variance weighted_BETA`)
all$se=ifelse(is.na(all$`Inverse variance weighted_SE`),all$`Wald ratio_SE`,all$`Inverse variance weighted_SE`)
all$category='lung cancer'
all=all[,c('category','reportedTrait', 'exp.file'      ,    'beta' ,    'se'    ,     'p')]


vb=rbind(all,all1)


fwrite(vb,'热图.csv')











# 加载所需的包
library(ggplot2)
library(ggrepel)
library(openxlsx)
library(data.table)
library(ComplexHeatmap)
library(circlize)
library(tidyr)

# 假设数据框名为 `aa`
aa = fread('热图.csv')
aa$exp.file=sub('.csv','',aa$exp.file)
# 转换为 data.table 格式
setDT(aa)

# 数据处理——将数据转换为宽格式，只保留 'beta' 值
aa$phenostring=aa$reportedTrait
wide_data <- aa[, .(beta = list(beta)), by = .(exp.file, phenostring)]  # 根据基因和类别进行分组
wide_data <- pivot_wider(wide_data, names_from = phenostring, values_from = beta)  # 转换为宽格式

# 将宽格式数据转为数据框，并设置行名
wide_data = as.data.frame(wide_data)
rownames(wide_data) = wide_data$exp.file
wide_data = wide_data[,-1]  # 删除基因列，只保留疾病相关的列
wide_data=as.data.frame(wide_data)
# 替换 NULL 值为 NA 或 0
wide_data[] <- lapply(wide_data, function(x) {
  x[sapply(x, is.null)] <-0  # 或者替换为 0：x[sapply(x, is.null)] <- 0
  return(x)
})

# 将所有列转换为数值型，确保没有字符型数据
wide_data[] <- lapply(wide_data, as.numeric)

# 为 p < 0.05 创建显著性标记
aa$Significant <- ifelse(aa$p < 0.05, TRUE, FALSE)

# 选择需要的列：exp.file, phenostring 和 Significant
data_selected <- aa[, .(Significant), by = .(exp.file, phenostring)]

# 将数据转换为宽格式，疾病类别作为列，基因作为行，值为 TRUE 或 FALSE
wide_data1 <- pivot_wider(data_selected, names_from = phenostring, values_from = Significant, values_fill = list(Significant = FALSE))

# 将宽格式数据转为数据框，并设置行名
wide_data1 = as.data.frame(wide_data1)
rownames(wide_data1) = wide_data1$exp.file
wide_data1 = wide_data1[,-1]
# 替换 NULL 值为 NA 或 0
wide_data1[] <- lapply(wide_data1, function(x) {
  x[sapply(x, is.null)] <-FALSE  # 或者替换为 0：x[sapply(x, is.null)] <- 0
  return(x)
})

wide_data1

# 定义热图中列的分组，这里只有一个组 'disease'
trait_groups = factor(c('lung cancer','lung cancer','lung cancer',rep("Breast cancer",8)), levels = c("Breast cancer",'lung cancer'))

# 定义颜色（可以根据需要调整）
disease_colors <- rainbow(length(unique(aa$phenostring)))

# 创建热图矩阵
mat = as.matrix(wide_data)  # 将数据框转换为矩阵

# 定义显著性矩阵（用于标记显著基因）
sig_mat <- wide_data1  # 直接使用原数据中的显著性值
pdf(file = '热图.pdf',10,10)
# 绘制热图
Heatmap(
  mat,
  name = "Beta",
  col = colorRamp2(c(-0.15, 0, 0.15), c("#2166ac", "white", "#b2182b")),  # 颜色梯度
  column_split = trait_groups,  # 列分组
  column_gap = unit(3, "mm"),  # 控制组间距
  column_title_gp = gpar(fontsize = 8, fontface = "bold"),  # 控制组名样式
  column_names_gp = gpar(col = disease_colors, fontsize = 10, fontface = "plain"),  # 设置列名颜色
  rect_gp = gpar(col = "#B0B0B0", lwd = 1),  # 设置边框颜色
  cluster_rows = FALSE,  # 不进行行聚类
  cluster_columns = FALSE,  # 不进行列聚类
  column_names_rot = 45,  # 旋转列名
  show_row_names = TRUE,  # 显示行名
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (sig_mat[i, j]) {  # 显示显著性标记
      grid.text("*", x, y, gp = gpar(fontsize = 10, fontface = "bold"))
    }
  },
  heatmap_legend_param = list(
    title = "Beta",
    at = c(-1, -0.5, 0, 0.5, 1),
    color_bar = "continuous",
    legend_direction = "vertical",
    legend_height = unit(4, "cm"),
    title_gp = gpar(fontsize = 10),
    labels_gp = gpar(fontsize = 9),
    tick = FALSE
  )
)
dev.off()


