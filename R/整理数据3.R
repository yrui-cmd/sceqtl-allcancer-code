setwd("PATH_TO_PROJECT_ROOT")
aF='Rectal cancer_Discovery cohort.xlsx'


library(data.table)

find=openxlsx::read.xlsx(paste0('./',aF))

find$Cell=unlist(lapply(find$Exposure,
  function(x){
    gene=strsplit(x,split = "_")[[1]]
    gene=gene[length(gene)]
    Cell_type=sub(paste0('_',gene),'',x)
    return(Cell_type)  }
  
  
))
table(find$Cell)


find$`Gene Symble`=unlist(lapply(find$Exposure,
                               function(x){
                                 gene=strsplit(x,split = "_")[[1]]
                                 gene=gene[length(gene)]
                                 return(gene)  }
                               
                               
))
find$or=find$OR
find$or_lci95=exp(find$Beta-1.96*find$SE)
find$or_uci95=exp(find$Beta+1.96*find$SE)


find$Method=ifelse(find$nSNPs==1,'Wald ratio','Inverse variance weighted')
find$'OR (95%CI)'<- ifelse(is.na(find$or), "", sprintf("%.3f(%.3f-%.3f)  ", find$or, find$or_lci95, find$or_uci95))
colnames(find)
find=find[find$P_FDR<0.05,]
library(data.table)
find=find[,c('Cell','Gene Symble','Outcome','Method','nSNPs','SE','Pval','OR (95%CI)')]
setwd("PATH_TO_PROJECT_ROOT")
writexl::write_xlsx(find,aF)
