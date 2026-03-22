mn=list()
for(kjlk in 3:11){
  find_file='PATH_TO_LOCAL_FILE'
  validata_file='PATH_TO_LOCAL_FILE'
  coloc_file='PATH_TO_LOCAL_FILE'
  
  
  library(data.table)
  library(readxl)
  a1=read_xlsx(find_file,sheet = kjlk)
  colnames(a1)=a1[1,]
  a1=a1[-1,]
  a1$Outcome
  kj=0
  a1$id=paste0(a1$Cell,'_',a1$`Gene Symble`,"_",a1$Outcome)
  for (she in 12:20){
    a2=read_xlsx(coloc_file,sheet = she)
    colnames(a2)=a2[1,]
    a2=a2[-1,]
    if (a2$Outcome[1]==a1$Outcome[1]){
      a2$id=paste0(a2$`Cell ID`,'_',a2$`Gene Symble`,"_",a2$Outcome)
      a3=merge(a1,a2,by = 'id')
      kj=nrow(a2)
    }
    
    
  }
  
  
  
  a3
  print(nrow(a1))
  print(kj)
  print(nrow(a3))
  
  va_f=list.files(validata_file)
  va_f=va_f[grepl('_Discovery cohort.xlsxmeta.csv',va_f)]
  for (she in va_f){
    a_validate=fread(file=she)
    if( a_validate$Outcome[1]==a1$Outcome[1]){
      id=paste0(a_validate[a_validate$Step=='meta' & a_validate$Pval<0.05,]$id,"_",
                a_validate[a_validate$Step=='meta' & a_validate$Pval<0.05,]$Outcome)
      
    }
    
  }
  
  a3=a3[a3$id %in% id,]
  print(paste0(a1$Outcome[1],'的行数'))
  print(nrow(a3))
  mn[[a1$Outcome[1]]]=a3
}

mn1=rbindlist(mn)
library(tidyverse)
kk=unique(mn1$Outcome.x)

mn_list <- list()  # 用来存储每次循环结果的列表
for (gh in kk){
  mn11=mn1[mn1$Outcome.x ==gh,]
  mn12=mn1[mn1$Outcome.x !=gh,]
  mn11=mn11[order(mn11$PP.H4,decreasing = T),]
  # 创建一个新的数据框 mnp，添加一个空行
  mnp <- data.frame(matrix(' ', ncol = ncol(mn11)))  # 创建空行（所有列为 NA）
  colnames(mnp) <- colnames(mn11)  # 设置新行的列名
  
  # 在 mn11 的最后添加一个空行
  mn11 <- rbind(mn11, mnp)
  mn_list[[gh]]=mn11
  
}
mn1=rbindlist(mn_list)
mn1$OR=as.numeric(unlist(lapply(strsplit(mn1$`OR (95%CI)`,split = "\\("),function(x)x[1])))

mn1$OR_1=unlist(lapply(strsplit(mn1$`OR (95%CI)`,split = "\\("),function(x)x[2]))
mn1$or_lci95=as.numeric(unlist(lapply(strsplit(mn1$OR_1,split = "\\-"),function(x)x[1])))
mn1$OR_1=unlist(lapply(strsplit(mn1$OR_1,split = "\\-"),function(x)x[2]))
mn1$or_uci95=as.numeric(unlist(lapply(strsplit(mn1$OR_1,split = "\\)"),function(x)x[1])))

library(scales)
mn1$PP.H4 <- percent(as.numeric(mn1$PP.H4), accuracy = 0.01)  # Convert to percentage with 2 decimals
mn1$`P-value` <- format(as.numeric(mn1$`P-value`), scientific = TRUE, digits = 3)
mn1$Method=ifelse(mn1$Method=="Inverse variance weighted",'IVW',mn1$Method)


dummydata <- data.frame(Cell=c('Cell type',paste0(mn1$Cell)),
                        Genes=c('eGene',mn1$`Gene Symble.x`),
                        Genes1=c('Method',mn1$Method),
                        Genes2=c('P-value',mn1$`P-value`),
                        Genes3=c('OR(95%Cl)',mn1$`OR (95%CI)`),
                        Genes4=c('PP.H4',mn1$PP.H4)
                        )

OR=c(NA,mn1$OR)
OR_lower=c(NA,mn1$or_lci95)
OR_up=c(NA,mn1$or_uci95)

print(nrow(dummydata)+1)
# Plot

library(dplyr)

dummydata <- dummydata %>%
  mutate(across(everything(), ~ ifelse(is.na(.), '', .)))

dummydata$Genes2 <- gsub("^\\s*NA\\s*$", ' ', dummydata$Genes2)  # 将"      NA"替换为 NA
dummydata$Cell <- recode(dummydata$Cell,
                             'CD4 Effector memory_TEMRA' = 'CD4 ET',
                             'CD4 Naive_Central memory T cell' = 'CD4 NC',
                             'CD4 SOX4 T cell' = 'CD4 SOX4',
                             'CD8 Effector memory' = 'CD8 ET',
                             'CD8 Naive_Central memory T cell' = 'CD8 NC',
                             'CD8 S100B T cell' = 'CD8 S100B',
                             'Classic Monocyte' = 'Mono C',
                             'Dendritic Cell' = 'DC',
                             'Memory B Cell' = 'B Mem',
                             'Naïve_Immature B Cell' = 'B IN',
                             'Natural Killer Cell' = 'NK',
                             'Natural Killer Recruiting Cell' = 'NK R',
                             'Non-classic Monocyte' = 'Mono NC',
                             'Plasma Cell' = 'Plasma')

dummydata$Genes=paste0(dummydata$Genes," (",dummydata$Cell,")")
dummydata=dummydata[,c('Genes',  'Genes2' ,  'Genes3', 'Genes4')]
pdf(paste0('正文森林图尝试.pdf'),7,10)

library(forestplot)


forestplot(dummydata, mean = OR,
           lower = OR_lower, 
           upper = OR_up,
           graph.pos = 3,   # Corrected typo here
           new_page = F,    # Corrected typo here
           xlog = TRUE, 
           clip = c(0.1,8),   # 设置列之间的间距
           colgap = unit(10, "mm"),  # 增加列间距
           xlab = "OR with 95% CI", 
           col = fpColors(box = c("red4"), 
                          lines = c("red4")),
           is.summary = c(TRUE, rep(FALSE, 10000)),
           boxsize = 0.15, 
           xticks = c(0.3, 1, 3),
           ci.vertices = TRUE,
           ci.vertices.height = 0.05,
           txt_gp = fpTxtGp(label = gpar(cex = 0.8), 
                            ticks = gpar(cex = 0.6), 
                            xlab = gpar(cex = 0.6), 
                            title = gpar(cex = 0.6)))|>
  fp_set_zebra_style('#F0F8FF')

dev.off()






