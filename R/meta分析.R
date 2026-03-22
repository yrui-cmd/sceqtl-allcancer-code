library(meta)
library(data.table)
setwd(file.path('PATH_TO_LOCAL_FILE'))
aV='Stomach cancer_Validation cohort.xlsx.csv'
setwd(file.path('PATH_TO_LOCAL_FILE'))
FILE='Stomach cancer_Discovery cohort.xlsx'

setwd(file.path('PATH_TO_LOCAL_FILE'))
av=fread(aV)
setwd(file.path('PATH_TO_LOCAL_FILE'))


setwd("PATH_TO_PROJECT_ROOT")
library(data.table)

aa=openxlsx::read.xlsx(FILE)
aa
print(aa$Outcome)
setwd(file.path('PATH_TO_LOCAL_FILE'))

meta0=aa
meta0$OR_low=exp(meta0$Beta-1.96*meta0$SE)
meta0$OR_up=exp(meta0$Beta+1.96*meta0$SE)
meta0=meta0[meta0$Exposure %in% av$Exposure,]
meta0=meta0[,c('Exposure','Outcome'  ,'OR','OR_low','OR_up','Step','Pval')]




meta1=av
meta1$OR_low=exp(meta1$Beta-1.96*meta1$SE)
meta1$OR_up=exp(meta1$Beta+1.96*meta1$SE)


meta1=meta1[,c('Exposure','Outcome'  ,'OR','OR_low','OR_up','Step','Pval')]



meta=rbind(meta0,meta1)
meta$id=paste0(meta$Exposure,'_',meta$Step)
mkli=list()
for (kj in unique(meta$Exposure)){
  mydata=meta[meta$Exposure==kj,]
  mydata$or=mydata$OR
  mydata$or_uci95=mydata$OR_up
  mydata$or_lci95=mydata$OR_low
  lnor<- log(mydata$or) 
  lnuci<-log(mydata$or_uci95)  
  lnlci<-log(mydata$or_lci95) 
  selnor<-(lnuci-lnlci)/(2*1.96)

  meta_rt=metagen(lnor,selnor,sm="OR",data=mydata,studlab=mydata$id)
  klj=summary(meta_rt)
effect_size <- exp(klj$random$TE ) # TE代表效应值（效应大小）
low= exp(klj$random$lower)
up= exp(klj$random$upper)
  mlk=data.frame(Exposure=kj    ,   Outcome=mydata$Outcome[1],Step='meta',id=kj, 
      or=effect_size, or_uci95=up,or_lci95=low,Pval=klj$random$p)
  mydata=mydata[,c('Exposure','Outcome', 'Step', 'id' ,'or' ,'or_uci95','or_lci95','Pval')]
  mydata=rbind(mydata,mlk)
mkli[[kj]]=mydata

  
}
mkli=rbindlist(mkli)
nrow(av)
nrow(mkli)
fwrite(mkli,paste0(FILE,'meta.csv'))
