for (outfile in unlist(lapply(strsplit(list.files()[grepl('_Validation cohort.xlsx',list.files())],split = '_'),function(x)x[1]))){
  
  
  aF=paste0(outfile,'_Discovery cohort.xlsx')
  aV=paste0(outfile,'_Validation cohort.xlsx')
  
  setwd(file.path('PATH_TO_LOCAL_FILE'))
  find=readxl::read_xlsx(aF)
  find=find[find$P_FDR<0.05,]
  
  validate=readxl::read_xlsx(aV)
  validate=validate[validate$Pval<0.05,]
  library(ggVennDiagram)
  library(tidyverse)
  
  gene_list <-list(   `Validation cohort` =validate$Exposure,`Discovery cohort`=find$Exposure     )
  venn <-Venn(gene_list)
  plot_shapes() #显示所有可用的shapes
  data <-ggVennDiagram::process_data(venn) #选择shape301
  locat_text=venn_setlabel(data)
  locat_text$X=5
  locat_text$Y=c(-3,7)
  ## 2) 区域标签数据 + 文本（数量 + 百分比）
  library(dplyr)
  library(ggplot2)
  library(scales)
  
  ## 1) 区域边界数据 + 计算百分比（按区域去重后求总数）
  reg  <- venn_regionedge(data)
  tot  <- reg %>% distinct(id, count) %>% summarise(t = sum(count, na.rm = TRUE)) %>% pull(t)
  reg  <- reg %>% mutate(pct = count / tot)   # 0–1
  
  lab  <- venn_regionlabel(data)
  tot2 <- sum(lab$count, na.rm = TRUE)        # 与 tot 相同
  lab  <- lab %>%
    mutate(pct = count / tot2,
           label = paste0(count, "\n", percent(pct, accuracy = 0.1)))
  
  ## 3) 画图：用百分比上色
  p <- ggplot() +
    # 区域用百分比着色
    geom_polygon(aes(X, Y, fill = pct, group = id), data = reg) +
    # 集合边
    geom_path(aes(X, Y, color = id, group = id),
              data = venn_setedge(data), linewidth = 2, show.legend = FALSE) +
    # 集合名称
    geom_text(aes(X, Y, label = name), data = locat_text) +
    # 区域标签：数量 + 百分比
    geom_text(aes(X, Y, label = label), data = lab) +
    # 百分比色标
    scale_fill_gradient(
      name   = "Proportion",
      labels = percent_format(accuracy = 1),
      limits = c(0, 1),
      low    = "darkgoldenrod2", high ="#BD0026"
    ) +
    scale_color_manual(values = c("#91C73E","#00B4C8","#F16922")) +
    coord_equal() + theme_void()
  ggsave(paste0(outfile,"_Discovery_Validation_venn1.pdf"), width =4, height =4, device ="pdf")
  
}

af_all=list()
for (outfile in unlist(lapply(strsplit(list.files()[grepl('_Validation cohort.xlsx',list.files())],split = '_'),function(x)x[1]))){
  
  
  aF=paste0(outfile,'_Discovery cohort.xlsx')
  setwd(file.path('PATH_TO_LOCAL_FILE'))
  find=readxl::read_xlsx(aF)
  af_all[[outfile]]=find
}

af_all=rbindlist(af_all)



aV_all=list()
for (outfile in unlist(lapply(strsplit(list.files()[grepl('_Validation cohort.xlsx',list.files())],split = '_'),function(x)x[1]))){
  
  
  aV=paste0(outfile,'_Validation cohort.xlsx')
  setwd(file.path('PATH_TO_LOCAL_FILE'))
  find=readxl::read_xlsx(aV)
  aV_all[[outfile]]=find
}

aV_all=rbindlist(aV_all)









