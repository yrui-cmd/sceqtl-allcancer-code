
library(ggplot2)

setwd("PATH_TO_PROJECT_ROOT")
aa=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE')




library(tidyverse)
mnm=list()
# 假设 aa 是您的数据框，包含 cell 和 phenotype 列
for (aas in unique(aa$cell)) {  # 循环遍历每个唯一的 'cell'
  bnm <- aa[aa$cell == aas, ]  # 根据 cell 值筛选数据
  bnm <- bnm %>%
    group_by(phenotype) %>%
    summarise(
      total_n2 = sum(n() ==2),  # 计算 n() > 1 的数量
      total_n1 = sum(n() == 1) ,
      total_n3 = sum(n() == 3), 
      total_n34 = sum(n() > 3), # 计算 n() == 1 的数量
    ) %>%
    ungroup()
  bnm1=data.frame(cell=aas,total_n34=sum(bnm$total_n34),
                  total_n1=sum(bnm$total_n1),total_n2=sum(bnm$total_n2),total_n3=sum(bnm$total_n3))
  
  # 您可以在这里进一步处理 bnm 或输出结果
  print(bnm1)
  mnm[[aas]]=bnm1
}
library(data.table)
mnm1=rbindlist(mnm)

sum(mnm1$total_n3)





library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork) 


data <- data.frame(
  SampleType = factor(c("1 SNP","2 SNP","3 SNP",'>3 SNP'), levels = c("1 SNP","2 SNP","3 SNP",'>3 SNP')),
  CellNumbers = c(8779,2209,992,2256)  
)

library(ggplot2)

pdf('SNPs.pdf',width = 7,height = 7)
# Create a horizontal bar plot with a single color for all bars
ggplot(data, aes(x = CellNumbers, y = SampleType)) +
  geom_bar(stat = "identity", width = 0.8, fill = "lightblue") +  # Set light blue color for all bars
  labs(
    x = "Gene Numbers",
    y = "Categories"  # Label for y-axis
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",   # Remove legend
    axis.text.x = element_text(size = 12),  # Control x-axis label size
    axis.text.y = element_text(size = 12),  # Control y-axis label size
    axis.title.x = element_text(size = 14),  # Control x-axis title size
    axis.title.y = element_text(size = 14),  # Control y-axis title size
    plot.margin = margin(10, 10, 10, 10),  # Adjust plot margins
    panel.background = element_blank(),  # Remove background color
    panel.grid = element_blank(),        # Remove gridlines
    axis.line = element_line(color = "black")  # Add axis lines
  )
dev.off()



data <- data.frame(
  SampleType = factor(c("1 SNP","2 SNP","3 SNP",'>3 SNP'), levels = c("1 SNP","2 SNP","3 SNP",'>3 SNP')),
  CellNumbers = c(8779,2209,992,2256) /sum(c(8779,2209,992,2256)) 
)

library(ggplot2)

pdf('SNPbaifenbi.pdf',width = 7,height = 7)
# Create a horizontal bar plot with a single color for all bars
ggplot(data, aes(x = CellNumbers, y = SampleType)) +
  geom_bar(stat = "identity", width = 0.8, fill = "lightblue") +  # Set light blue color for all bars
  labs(
    x = "Gene Proportions",  # x轴标签为"Gene Proportions"（基因比例）
    y = "Categories"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",   # Remove legend
    axis.text.x = element_text(size = 12),  # Control x-axis label size
    axis.text.y = element_text(size = 12),  # Control y-axis label size
    axis.title.x = element_text(size = 14),  # Control x-axis title size
    axis.title.y = element_text(size = 14),  # Control y-axis title size
    plot.margin = margin(10, 10, 10, 10),  # Adjust plot margins
    panel.background = element_blank(),  # Remove background color
    panel.grid = element_blank(),        # Remove gridlines
    axis.line = element_line(color = "black")  # Add axis lines
  )
dev.off()
