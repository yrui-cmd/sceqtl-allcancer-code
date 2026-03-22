library(forestplot)
library(data.table)
setwd("PATH_TO_PROJECT_ROOT")
file='Thyroid cancer_Discovery cohort.xlsxmeta.csv'

fi=fread(file)
exposure=unique(fi$Exposure)
disease=unique(fi$Outcome)
find=fi[fi$Step=='Discovery cohort',]
find=find[,c('Exposure','or','or_uci95','or_lci95','Pval')]
colnames(find)=c('Exposure','or_find','or_uci95_find','or_lci95_find','Pval_find')

validate=fi[fi$Step=="Validation cohort",]
validate=validate[,c('Exposure','or','or_uci95','or_lci95','Pval')]
colnames(validate)=c('Exposure','or_validate','or_uci95_validate','or_lci95_validate','Pval_validate')

meta=fi[fi$Step=="meta",]
meta=meta[,c('Exposure','or','or_uci95','or_lci95','Pval')]
colnames(meta)=c('Exposure','or_meta','or_uci95_meta','or_lci95_meta','Pval_meta')


all=merge(find,validate,by ='Exposure' )

all=merge(all,meta,by ='Exposure' )



all$Gene=unlist(lapply(all$Exposure,function(x){
  vb=strsplit(x,split = "_")[[1]]
  vb=vb[length(vb)]
  return(vb)
}))
all$Cell=unlist(lapply(all$Exposure,function(x){
  vb=strsplit(x,split = "_")[[1]]
  vb1=vb[length(vb)]
  vb=sub(paste0("_",vb1),'',x)
  return(vb)
}))
all=all[order(all$Pval_meta),]
all$'OR(95%Cl)_find'= ifelse(is.na(all$or_find), "", sprintf("%.2f (%.2f - %.2f)  ", all$or_find, all$or_lci95_find, all$or_uci95_find))
all$'OR(95%Cl)_Validation'= ifelse(is.na(all$or_validate), "", sprintf("%.2f (%.2f - %.2f)  ", all$or_validate, all$or_lci95_validate, all$or_uci95_validate))
all$'OR(95%Cl)_combine'= ifelse(is.na(all$or_meta), "", sprintf("%.2f (%.2f - %.2f)  ", all$or_meta, all$or_lci95_meta, all$or_uci95_meta))
all$Pval_find <- ifelse(all$Pval_find < 0.01, "<0.01", sprintf("%.2f", all$Pval_find))
all$Pval_validate <- ifelse(all$Pval_validate < 0.01, "<0.01", sprintf("%.2f", all$Pval_validate))
all$Pval_meta <- ifelse(all$Pval_meta < 0.01, "<0.01", sprintf("%.2f", all$Pval_meta))



dummydata <- data.frame(Cell=c('Cell type',paste0(all$Cell)),
                        Genes=c('eGene',all$Gene),
                        Genes=c('OR(95%Cl)_f',all$`OR(95%Cl)_find`),
                        Genes=c('Pvalue_f',all$`Pval_find`),
                        Genes=c('OR(95%Cl)_V',all$`OR(95%Cl)_Validation`),
                        Genes=c('Pvalue_V',all$`Pval_validate`),
                        Genes=c('OR(95%Cl)_c',all$`OR(95%Cl)_combine`),
                        Genes=c('Pvalue_c',all$`Pval_meta`))
OR=cbind (c(NA,all$or_find), c(NA,all$or_validate), c(NA,all$or_meta))
OR_lower=cbind (c(NA,all$or_lci95_find), c(NA,all$or_lci95_validate), c(NA,all$or_lci95_meta))
OR_up=cbind (c(NA,all$or_uci95_find), c(NA,all$or_uci95_validate), c(NA,all$or_uci95_meta))

print(nrow(dummydata)+1)
# Plot
pdf(paste0(disease,'_meta.pdf'),10,20)
forestplot(dummydata, mean = OR,
           lower = OR_lower, 
           upper = OR_up,
           graph.pos=3,
           new_page = F,
           clip = c(0.1,50),   # 设置列之间的间距
           colgap = unit(1, "mm"),  # 增加列间距
           lineheight = unit(10,"mm"),
           line.margin = .25,
           xlog = TRUE, xlab = "OR with 95% CI", 
           col = fpColors(box = c("#5AAE61", "skyblue3","red4"), 
                          lines = c("#5AAE61", "skyblue3","red4")),
           
           fn.ci_norm = fpDrawCircleCI,
           is.summary = c(TRUE,rep(FALSE,10000)), 
           boxsize = 0.1, 
           xticks = c(0.25,0.5, 1,2.5,5),
           legend = c("Discovery", "Validation", "Combined"),
           txt_gp = fpTxtGp(                # 文本样式的设置
             label = gpar(cex = 0.6),       # 标签的大小
             ticks = gpar(cex = 1),         # 刻度标记的大小
             xlab = gpar(cex = 0.9),        # x轴标签的大小
             title = gpar(cex = 1.2)        # 标题的大小
           ),
           hrzl_lines = list(               # 水平线样式的设置
             "1" = gpar(lty = 1, lwd = 2),  # 均值线
             "2" = gpar(lty = 2),           # 下限和上限之间的虚线
         '22'= gpar(lwd = 2, lty = 1, columns = c(4:9))  ),
           vertices = TRUE,
           ci.vertices.height = 0.05,        # 置信区间顶点的高度
           legend_args = fpLegend(pos = list(x = 0.5, y = 1)),# 设置列间距，增加列与列之间的空隙

)

dev.off()




