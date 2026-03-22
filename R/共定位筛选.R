setwd("PATH_TO_PROJECT_ROOT")
library(data.table)
FILE='finngen_R12_C3_BREAST_EXALLC.gzbiaozhun.gz共定位.csv'
aa=fread(FILE)
aa=as.numeric(sub('%','',aa$PP_H4))
sum(aa>50)



setwd("PATH_TO_PROJECT_ROOT")
library(data.table)
FILE='finngen_R12_C3_CERVIX_UTERI_EXALLC.gzbiaozhun.gz共定位.csv'
aa=fread(FILE)
aa=as.numeric(sub('%','',aa$PP_H4))
sum(aa>50)




setwd("PATH_TO_PROJECT_ROOT")
library(data.table)
FILE='finngen_R12_C3_PROSTATE_EXALLC.gzbiaozhun.gz共定位.csv'
aa=fread(FILE)
aa=as.numeric(sub('%','',aa$PP_H4))
sum(aa>50)




setwd("PATH_TO_PROJECT_ROOT")
library(data.table)
FILE='finngen_R12_C3_STOMACH_EXALLC.gzbiaozhun.gz共定位.csv'
aa=fread(FILE)
aa=as.numeric(sub('%','',aa$PP_H4))
sum(aa>50)




setwd("PATH_TO_PROJECT_ROOT")
library(data.table)
FILE='finngen_R12_C3_THYROID_GLAND_EXALLC.gzbiaozhun.gz共定位.csv'
aa=fread(FILE)
aa=as.numeric(sub('%','',aa$PP_H4))
sum(aa>50)



setwd("PATH_TO_PROJECT_ROOT")
library(data.table)
FILE='finngen_R12_C3_NSCLC_SQUAM_EXALLC.gzbiaozhun.gz共定位.csv'
aa=fread(FILE)
aa=as.numeric(sub('%','',aa$PP_H4))
sum(aa>50)


setwd("PATH_TO_PROJECT_ROOT")
library(data.table)
FILE='finngen_R12_C3_RECTUM_EXALLC.gzbiaozhun.gz共定位.csv'
aa=fread(FILE)
aa=as.numeric(sub('%','',aa$PP_H4))
sum(aa>50)