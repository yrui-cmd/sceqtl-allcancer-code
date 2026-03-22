library(UpSetR)
library(data.table)
aa=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE')
aa$cell=sub('\\/','_',aa$cell)
all_gene=unique(aa$phenotype)

lis=list()
for (cell1 in unique(aa$cell)){
  
  iuy=aa[aa$cell==cell1,]
  cc=data.frame(gene=all_gene)
  cc[[cell1]]=ifelse(cc$gene %in% iuy$phenotype,1,0)
  lis[[cell1]]=cc
}

final_result = Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE), lis)
rownames(final_result)=final_result[,1]
final_result=final_result[,-1]
# 将每行数据拼接为一个唯一的字符串（例如，将所有列合并为一行）
row_string <- apply(final_result, 1, paste, collapse = "_")

# 计算每行出现的次数
row_count <- table(row_string)

# 只保留重复出现超过5次的行
final_result_filtered <- final_result[row_string %in% names(row_count[row_count > 5]), ]

# 为每个免疫细胞类型分配一个颜色
color_vector <- c('#F1997B','#F38B2F','#A5405E','#088C00','#214EA7','#DB6C76','#7552A7','#DCA0DD','#F2E851','#F1B543','#BF7533','#592E13', '#6E8EA5','#F2CDCF')

# 生成第一个查询列表
queries_list <- lapply(unique(aa$cell), function(cell_type) {
  # 为每个免疫细胞类型指定一个颜色
  color <- color_vector[which(unique(aa$cell) == cell_type)]  # 根据细胞类型选择颜色
  list(query = intersects, params = cell_type, color = color, active = TRUE)
})

# 添加特定的查询，例如 Memory B Cell
queries_list1 <- list(list(query = intersects, params =unique(aa$cell), color = 'red', active = TRUE))

# 合并两个查询列表
merged_queries_list <- append(queries_list, queries_list1)

sets_bar_color <- color_vector[1:length(unique(aa$cell))]  # 确保颜色与免疫细胞类型数量一致
# 为每个免疫细胞类型分配一个颜色

# 使用合并后的查询列表绘制UpSet图
pdf('gene_upset.pdf', 20, 5,onefile = F)
upset(final_result, 
      nset = 14, 
      nintersects = 100, 
      order.by = c('degree', 'freq'), 
      decreasing = c(TRUE, TRUE),
      queries = merged_queries_list, 
      sets.bar.color = 'black',  # 设置横向条形图的颜色，按顺序匹配
      main.bar.color = "black")  # 设置主图条形图的颜色
dev.off()





library(UpSetR)
library(data.table)
aa=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE')
aa$cell=sub('\\/','_',aa$cell)
all_gene=unique(aa$RSID)

lis=list()
for (cell1 in unique(aa$cell)){
  
  iuy=aa[aa$cell==cell1,]
  cc=data.frame(gene=all_gene)
  cc[[cell1]]=ifelse(cc$gene %in% iuy$RSID,1,0)
  lis[[cell1]]=cc
}

final_result = Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE), lis)
rownames(final_result)=final_result[,1]
final_result=final_result[,-1]
# 将每行数据拼接为一个唯一的字符串（例如，将所有列合并为一行）
row_string <- apply(final_result, 1, paste, collapse = "_")

# 计算每行出现的次数
row_count <- table(row_string)

# 只保留重复出现超过5次的行

color_vector <- c('#F1997B','#F38B2F','#A5405E','#088C00','#214EA7','#DB6C76','#7552A7','#DCA0DD','#F2E851','#F1B543','#BF7533','#592E13', '#6E8EA5','#F2CDCF')

# 生成第一个查询列表
queries_list <- lapply(unique(aa$cell), function(cell_type) {
  # 为每个免疫细胞类型指定一个颜色
  color <- color_vector[which(unique(aa$cell) == cell_type)]  # 根据细胞类型选择颜色
  list(query = intersects, params = cell_type, color = color, active = TRUE)
})



# 合并两个查询列表


sets_bar_color <- color_vector[1:length(unique(aa$cell))]  # 确保颜色与免疫细胞类型数量一致
# 为每个免疫细胞类型分配一个颜色

# 使用合并后的查询列表绘制UpSet图
pdf('SNP_upset.pdf', 20, 5,onefile = F)
upset(final_result, 
      nset = 14, 
      nintersects = 100, 
      order.by = c('degree', 'freq'), 
      decreasing = c(TRUE, TRUE),
      queries = queries_list, 
      sets.bar.color = 'black',  # 设置横向条形图的颜色，按顺序匹配
      main.bar.color = "black")  # 设置主图条形图的颜色
dev.off()





library(UpSetR)
library(data.table)
aa=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE')
aa$cell=sub('\\/','_',aa$cell)
all_gene=unique(aa$phenotype)

lis=list()
for (cell1 in unique(aa$cell)){
  
  iuy=aa[aa$cell==cell1,]
  cc=data.frame(gene=all_gene)
  cc[[cell1]]=ifelse(cc$gene %in% iuy$phenotype,1,0)
  lis[[cell1]]=cc
}

final_result = Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE), lis)
rownames(final_result)=final_result[,1]
final_result=final_result[,-1]

final_result=final_result[rowSums(final_result)==1,]


for (colnma in colnames(final_result)){
  tryCatch({
    gene_down <-unique(rownames(final_result[final_result[[colnma]]==1,])) 
    
    
    
    library(tidyverse)        # 数据清洗与可视化核心包（包含 ggplot2, dplyr 等）
    library(readxl)           # 用于读取Excel文件
    library(patchwork)        # 用于拼图（plot_grid）
    library(ggrepel)          # 用于添加标签，避免文字重叠
    library(ggtext)
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(aPEAR)
    
    
    # 使用clusterProfiler包进行GO富集分析
    ego_down <- enrichGO(gene          = gene_down,
                         keyType       = "SYMBOL",
                         OrgDb         = org.Hs.eg.db,
                         pAdjustMethod = "BH",
                         ont           = "BP",
                         pvalueCutoff  = 0.05,
                         qvalueCutoff  = 0.05,
                         readable      = TRUE,
                         maxGSSize     = 1500)
    ego_down_plot_data <- ego_down@result %>% filter(qvalue < 0.05)
    print(ego_down_plot_data$Description)
    print(colnma)
    # 使用aPEAR包进行网络图绘制
    p2 <- enrichmentNetwork(ego_down_plot_data, 
                            simMethod = 'jaccard',
                            drawEllipses = TRUE, 
                            fontSize = 4.5)
    
    p3 <- p2 + 
      scale_color_gradient(low = "blue", high = "white") +
      ggtitle(colnma)
    pdf(paste0(colnma,'_GO_BP.pdf'),7,7)
    print(p3)
    dev.off()
  },error=function(x){
    NULL
  })
  
  
}









