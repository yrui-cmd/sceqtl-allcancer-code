library(data.table)
library("pacman")
# 使用“p_load”函数加载所需的R包
# 在加载这些包之前，“pacman”会先检查是否已经安装，如果没有会自动安装
p_load(VariantAnnotation,gwasglue,dplyr,tidyr,CMplot)
p_load_gh("mrcieu/gwasglue")


setwd("PATH_TO_PROJECT_ROOT")

# 加载必要包
library(data.table)
library(biomaRt)
library(dplyr)
library(data.table)
cv=lapply(list.files('PATH_TO_LOCAL_FILE',pattern ='_rg_results.csv',full.names = T ), function(x){
  vm=fread(x)
  vm$id=basename(x)
  return(vm)
})
cv=rbindlist(cv,fill=TRUE)
cv$id=sub('_buildGRCh37.tsv.gz_THYROID_GLAND_rg_results.csv','',cv$id)
setwd("PATH_TO_PROJECT_ROOT")

cankao=fread('PATH_TO_LOCAL_FILE')
cankao$phenocode=cankao$accessionId

cv=merge(cv,cankao,by.x='id',by.y = 'phenocode')
cv=cv[!is.na(cv$rg),]
cv=cv[,c('id','reportedTrait', 'trait2'      ,    'rg' ,    'rg_se'    ,     'rg_p')]
cv=cv[cv$rg<=1 & cv$rg>=-1,]
cv$fdr=p.adjust(cv$rg_p,method = 'BH')


# 读取 CSV 文件
# 请确认路径和文件名正确，且编码格式支持中文目录
expo_data_MR <- cv

expo_data_MR_annot=expo_data_MR
print(head(expo_data_MR_annot))
expo_data_MR_annot$gene=expo_data_MR_annot$reportedTrait
# 假设你想生成22个类别的标签
# 设置随机种子以保证结果可重复
set.seed(123)

# 生成 chrom 列，随机分配22个组
chrom_labels <- paste("Group", 1:8)
expo_data_MR_annot$chrom <- sample(chrom_labels, size = nrow(expo_data_MR_annot), replace = TRUE)

# 按照 chrom 列生成 pos 列
expo_data_MR_annot$pos <- ave(1:nrow(expo_data_MR_annot), expo_data_MR_annot$chrom, FUN = seq_along)

# 为相同 chrom 的 pos 添加一个小随机扰动 [-100, 100]
expo_data_MR_annot$pos <- expo_data_MR_annot$pos + sample(-100:300, size = nrow(expo_data_MR_annot), replace = TRUE)

# 查看结果
head(expo_data_MR_annot)


expo_data_MR_annot=expo_data_MR_annot[,.(gene , chrom, pos,fdr)]



expo_data_MR=expo_data_MR_annot


expo_data_MR_annot1=expo_data_MR_annot[expo_data_MR_annot$fdr<0.05,]$gene
expo_data_MR_annot1=expo_data_MR_annot1[c(16,17,26)]
# 准备绘制曼哈顿图的数据
# 保留需要的列
expo_data_MR <- expo_data_MR %>% 
  dplyr::select(gene, chrom, pos, fdr) %>% # 选择需要的4列
  dplyr:: rename(SNP=gene,
                 CHR = chrom, # 重命名列名
                 BP = pos,  
                 pvalue = fdr)
pvalfilter=0.05
# 绘制曼哈顿图                      
# 更新 axis 参数，确保 ticks 和 label 长度一致
pdf('THYROID_mhdtu.pdf',10,4)
CMplot(expo_data_MR, 
       col=c('#3962E3','#80A6E2'),
       plot.type="m",
       ylim=c(0,max(log10(expo_data_MR$pvalue))+5),   # 设置y轴限制
       LOG10=TRUE,   # 以对数形式显示p值
       threshold=pvalfilter, # 设置显著性阈值
       threshold.lwd=1, # 阈值线宽度
       threshold.lty=1, # 阈值线型
       signal.cex=1, # 点的大小
       chr.den.col=NULL,  
       cex=1, # 点的大小
       bin.size=1e5, # 染色体分块大小 
       file="pdf", # 输出文件类型“jpg”, “pdf”, “tiff”
       file.output=F, # 输出文件
       width=16, # 图片宽度
       height=8, # 图片高度  
       verbose=TRUE)

dev.off()

