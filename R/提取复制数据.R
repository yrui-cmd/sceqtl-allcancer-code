setwd(file.path('PATH_TO_LOCAL_FILE'))
aV='Thyroid cancer_Validation cohort.xlsx'
FILE='Supplementary Table.xlsx'



setwd(file.path('PATH_TO_LOCAL_FILE'))
av=openxlsx::read.xlsx(aV)

setwd("PATH_TO_PROJECT_ROOT")
library(data.table)

aa=openxlsx::read.xlsx(FILE,sheet = 17)
aa
print(aa$X3)
setwd(file.path('PATH_TO_LOCAL_FILE'))






colnames(aa)=aa[1,]
aa=aa[-1,]

nrow(aa[as.numeric(aa$PP.H4)>0.5,])
aa=aa[as.numeric(aa$PP.H4)>0.5,]
aa=paste0(aa$`Cell ID`,'_',aa$`Gene Symble`)


av=av[av$Exposure %in% aa,]



print(nrow(av))
print(length(aa)==nrow(av))
setwd("PATH_TO_PROJECT_ROOT")
av$P_FDR=p.adjust(av$Pval,method = 'BH')
aa[!aa %in% av$Exposure]
fwrite(av,paste0(aV,'.csv'))

