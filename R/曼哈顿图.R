

library(data.table)
library("pacman")
# 使用“p_load”函数加载所需的R包
# 在加载这些包之前，“pacman”会先检查是否已经安装，如果没有会自动安装
p_load(VariantAnnotation,gwasglue,dplyr,tidyr,CMplot)
p_load_gh("mrcieu/gwasglue")

library(furrr)
library(data.table)
library(tidyverse)
setwd("PATH_TO_PROJECT_ROOT")

# 加载必要包
library(data.table)
library(biomaRt)
library(dplyr)
file='Colon cancer_Discovery cohort.xlsx'
# 读取 CSV 文件
# 请确认路径和文件名正确，且编码格式支持中文目录
expo_data_MR <- openxlsx::read.xlsx(file)
expo_data_MR$qval=p.adjust(expo_data_MR$Pval,method = 'BH')

expo_data_MR$Cell=unlist(lapply(expo_data_MR$Exposure,
                        function(x){
                          gene=strsplit(x,split = "_")[[1]]
                          gene=gene[length(gene)]
                          Cell_type=sub(paste0('_',gene),'',x)
                          return(Cell_type)  }
                        
                        
))
table(expo_data_MR$Cell)


expo_data_MR$`Gene`=unlist(lapply(expo_data_MR$Exposure,
                                 function(x){
                                   gene=strsplit(x,split = "_")[[1]]
                                   gene=gene[length(gene)]
                                   return(gene)  }
                                 
                                 
))
expo_data_MR$id=paste0(expo_data_MR$Gene,"_",expo_data_MR$Cell)

cankao <- openxlsx::read.xlsx("PATH_TO_LOCAL_FILE")
cankao$id=paste0(cankao$phenotype,"_",cankao$cell)
cankao <- cankao %>% 
  group_by(id) %>% 
  arrange(pval) %>%
  slice_min(pval, n = 1) %>%  # 获取每个 id 分组中 pval 最小的行
  ungroup()
cankao=cankao[,c('id','chr' , 'pos')]
cankao=cankao[!duplicated(cankao$id),]
expo_data_MR1=merge(expo_data_MR,cankao,by='id')

table(expo_data_MR1$Cell)
library(dplyr)

# 定义一个映射关系，将原始细胞类型替换为简短的代号
expo_data_MR1$Cell <- recode(expo_data_MR1$Cell,
                                  'CD4 Effector memory/TEMRA' = 'cd4et',
                                  'CD4 Naive/Central memory T cell' = 'cd4nc',
                                  'CD4 SOX4 T cell' = 'cd4sox4',
                                  'CD8 Effector memory' = 'cd8et',
                                  'CD8 Naive/Central memory T cell' = 'cd8nc',
                                  'CD8 S100B T cell' = 'cd8s100b',
                                  'Classic Monocyte' = 'monoc',
                                  'Dendritic Cell' = 'dc',
                                  'Memory B Cell' = 'bmem',
                                  'Naïve/Immature B Cell' = 'bin',
                                  'Natural Killer Cell' = 'nk',
                                  'Natural Killer Recruiting Cell' = 'nkr',
                                  'Non-classic Monocyte' = 'mononc',
                                  'Plasma Cell' = 'plasma')
expo_data_MR1$id=paste0(expo_data_MR1$Gene,"_",expo_data_MR1$Cell)

expo_data_MR2=expo_data_MR1[expo_data_MR1$qval<0.05,]$id
np=expo_data_MR1[expo_data_MR1$qval<0.05,]
np=np[which.max(np$Pval),'Pval']
# 查看替换后的结果
table(expo_data_MR1$Cell)
expo_data_MR1 <- expo_data_MR1 %>% 
  dplyr::select(id, chr, pos, Pval) %>% # 选择需要的4列
  dplyr:: rename(SNP=id,
                 CHR = chr, # 重命名列名
                 BP = pos,  
                 pvalue = Pval)%>%  arrange(CHR)



# 绘制曼哈顿图             
pdf(paste0(file,'manhadun.pdf'),20,10)
CMplot(expo_data_MR1, 
       col=c("#4197d8", "#f8c120", "#413496", "#495226",
              "#83d3ad", "#7c162c", "#26755d"),
       plot.type="m",
       ylim=c(0,max(-log10(expo_data_MR1$pvalue)+5)),   # 设置y轴限制
       LOG10=TRUE,   # 以对数形式显示p值
       threshold=	np, # 设置显著性阈值
       threshold.lwd=1, # 阈值线宽度
       threshold.lty=1, # 阈值线型
       signal.cex=1, # 点的大小
       chr.den.col=NULL,   pch = 16,    
       cex=0.8, # 点的大小
       bin.size=1e5, # 染色体分块大小 
       file="pdf", # 输出文件类型“jpg”, “pdf”, “tiff”
       file.output=F, # 输出文件
       width=16, # 图片宽度
       height=8, # 图片高度  
       verbose=TRUE,highlight =expo_data_MR2,       highlight.col = "red",
       highlight.cex = 1,highlight.pch = 16,
       ,highlight.text.cex = 0.5)  # 是否打印过程信息
dev.off()




