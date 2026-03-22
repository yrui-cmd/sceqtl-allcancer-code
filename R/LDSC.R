library(ldscr)

library(data.table)
library(tidyverse)
setwd( "PATH_TO_LOCAL_FILE")
data_1 <- fread("finngen_R12_C3_BREAST_EXALLC.gzbiaozhun.gz")
head(data_1)
data_1$z <- data_1$b /data_1$se   #改列名
data_1$samplesize =246348



data_1 <- dplyr::select(data_1, SNP, alt , ref , samplesize , z) #之前的列名
colnames(data_1) <- c("SNP","A1","A2","N","Z")
df_data_1 <- data_1 %>% filter(SNP != 'NA') %>%
  filter(!grepl(',', SNP)) %>%
  filter((A1 %in% c('A','T','C','G'))) %>%
  filter((A2 %in% c('A','T','C','G'))) %>% 
  distinct(SNP, .keep_all = TRUE) %>% na.omit()
rm(data_1)
gc()



data_2 <- fread("finngen_R12_C3_CERVIX_UTERI_EXALLC.gzbiaozhun.gz")
head(data_2)
data_2$z <- data_2$b /data_2$se   #改列名
data_2$samplesize =222956



data_2 <- dplyr::select(data_2, SNP, alt , ref , samplesize , z) #之前的列名
colnames(data_2) <- c("SNP","A1","A2","N","Z")
df_data_2 <- data_2 %>% filter(SNP != 'NA') %>%
  filter(!grepl(',', SNP)) %>%
  filter((A1 %in% c('A','T','C','G'))) %>%
  filter((A2 %in% c('A','T','C','G'))) %>% 
  distinct(SNP, .keep_all = TRUE) %>% na.omit()
rm(data_2)
gc()





setwd( "PATH_TO_LOCAL_FILE")
data_3 <- fread("finngen_R12_C3_NSCLC_SQUAM_EXALLC.gzbiaozhun.gz")
head(data_3)
data_3$z <- data_3$b /data_3$se   #改列名
data_3$samplesize =380647




data_3 <- dplyr::select(data_3, SNP, alt , ref , samplesize , z) #之前的列名
colnames(data_3) <- c("SNP","A1","A2","N","Z")
df_data_3 <- data_3 %>% filter(SNP != 'NA') %>%
  filter(!grepl(',', SNP)) %>%
  filter((A1 %in% c('A','T','C','G'))) %>%
  filter((A2 %in% c('A','T','C','G'))) %>% 
  distinct(SNP, .keep_all = TRUE) %>% na.omit()
rm(data_3)
gc()



data_4 <- fread("finngen_R12_C3_RECTUM_EXALLC.gzbiaozhun.gz")
head(data_4)
data_4$z <- data_4$b /data_4$se   #改列名
data_4$samplesize =383593




data_4 <- dplyr::select(data_4, SNP, alt , ref , samplesize , z) #之前的列名
colnames(data_4) <- c("SNP","A1","A2","N","Z")
df_data_4 <- data_4 %>% filter(SNP != 'NA') %>%
  filter(!grepl(',', SNP)) %>%
  filter((A1 %in% c('A','T','C','G'))) %>%
  filter((A2 %in% c('A','T','C','G'))) %>% 
  distinct(SNP, .keep_all = TRUE) %>% na.omit()
rm(data_4)
gc()




setwd( "PATH_TO_LOCAL_FILE")
data_5 <- fread("finngen_R12_C3_STOMACH_EXALLC.gzbiaozhun.gz")
head(data_5)
data_5$z <- data_5$b /data_5$se   #改列名
data_5$samplesize =381045





data_5 <- dplyr::select(data_5, SNP, alt , ref , samplesize , z) #之前的列名
colnames(data_5) <- c("SNP","A1","A2","N","Z")
df_data_5 <- data_5 %>% filter(SNP != 'NA') %>%
  filter(!grepl(',', SNP)) %>%
  filter((A1 %in% c('A','T','C','G'))) %>%
  filter((A2 %in% c('A','T','C','G'))) %>% 
  distinct(SNP, .keep_all = TRUE) %>% na.omit()
rm(data_5)
gc()



data_6 <- fread("finngen_R12_C3_THYROID_GLAND_EXALLC.gzbiaozhun.gz")
head(data_6)
data_6$z <- data_6$b /data_6$se   #改列名
data_6$samplesize =381608



data_6 <- dplyr::select(data_6, SNP, alt , ref , samplesize , z) #之前的列名
colnames(data_6) <- c("SNP","A1","A2","N","Z")
df_data_6 <- data_6 %>% filter(SNP != 'NA') %>%
  filter(!grepl(',', SNP)) %>%
  filter((A1 %in% c('A','T','C','G'))) %>%
  filter((A2 %in% c('A','T','C','G'))) %>% 
  distinct(SNP, .keep_all = TRUE) %>% na.omit()
rm(data_6)
gc()






path1=paste0("PATH_TO_LOCAL_FILE",'LDSC_BREAST')
exit=list.files(path1,full.names =F,pattern = 'rg_results.csv$' )
exit=sub('_BREAST_rg_results.csv','',exit)

bb=list.files('PATH_TO_LOCAL_FILE',full.names = T)
bb

for (
  i in 1:length(bb)
){
  print(i)
  aa=bb[i]
    ff=basename(aa)
    if( !ff %in% exit){

      
      tempdir()
      data <- fread(aa)
      data=data[grepl('rs',data$variant_id),]
      data$z <- data$beta /data$standard_error   #改列名
      data$samplesize =data$N
      df <- dplyr::select(data, variant_id , effect_allele , other_allele , samplesize , z) #之前的列名
      colnames(df) <- c("SNP","A1","A2","N","Z")
      df <- df %>% filter(SNP != 'NA') %>%
        filter(!grepl(',', SNP)) %>%
        filter((A1 %in% c('A','T','C','G'))) %>%
        filter((A2 %in% c('A','T','C','G'))) %>% 
        distinct(SNP, .keep_all = TRUE) %>% na.omit()
      tryCatch({
        path1=paste0("PATH_TO_LOCAL_FILE",'LDSC_BREAST')
        dir.create(path1)
        setwd(path1)
        fwrite(data.frame(), paste0(ff,"_BREAST_rg_results.csv"))
        rg_res <- ldscr::ldsc_rg(
          munged_sumstats = list(
            "trait1" = df,
            "BREAST cancer" = df_data_1),
          ancestry = "EUR"
        )
        fwrite(as.data.frame(rg_res$rg), paste0(ff,"_BREAST_rg_results.csv"))
        
        fwrite(as.data.frame(rg_res$h2), paste0(ff,"_BREAST_h2_results.csv"))
        
        path1=paste0("PATH_TO_LOCAL_FILE",'LDSC_CERVIX_UTERI')
        dir.create(path1)
        setwd(path1)
        rg_res <- ldscr::ldsc_rg(
          munged_sumstats = list(
            "trait1" = df,
            "CERVIX_UTERI" = df_data_2),
          ancestry = "EUR"
        )
        fwrite(as.data.frame(rg_res$rg), paste0(ff,"_CERVIX_UTERI_rg_results.csv"))
        
        fwrite(as.data.frame(rg_res$h2), paste0(ff,"_CERVIX_UTERI_h2_results.csv"))
        
        path1=paste0("PATH_TO_LOCAL_FILE",'LDSC_NSCLC')
        dir.create(path1)
        setwd(path1)
        rg_res <- ldscr::ldsc_rg(
          munged_sumstats = list(
            "trait1" = df,
            "NSCLC" = df_data_3),
          ancestry = "EUR"
        )
        fwrite(as.data.frame(rg_res$rg), paste0(ff,"_NSCLC_rg_results.csv"))
        
        fwrite(as.data.frame(rg_res$h2), paste0(ff,"_NSCLC_h2_results.csv"))
        
        path1=paste0("PATH_TO_LOCAL_FILE",'LDSC_RECTUM')
        dir.create(path1)
        setwd(path1)
        rg_res <- ldscr::ldsc_rg(
          munged_sumstats = list(
            "trait1" = df,
            "RECTUM" = df_data_4),
          ancestry = "EUR"
        )
        fwrite(as.data.frame(rg_res$rg), paste0(ff,"_RECTUM_rg_results.csv"))
        
        fwrite(as.data.frame(rg_res$h2), paste0(ff,"_RECTUM_h2_results.csv"))
        
        path1=paste0("PATH_TO_LOCAL_FILE",'LDSC_STOMACH')
        dir.create(path1)
        setwd(path1)
        rg_res <- ldscr::ldsc_rg(
          munged_sumstats = list(
            "trait1" = df,
            "STOMACH" = df_data_5),
          ancestry = "EUR"
        )
        fwrite(as.data.frame(rg_res$rg), paste0(ff,"_STOMACH_rg_results.csv"))
        
        fwrite(as.data.frame(rg_res$h2), paste0(ff,"_STOMACH_h2_results.csv"))
        
        path1=paste0("PATH_TO_LOCAL_FILE",'LDSC_THYROID_GLAND')
        dir.create(path1)
        setwd(path1)
        rg_res <- ldscr::ldsc_rg(
          munged_sumstats = list(
            "trait1" = df,
            "THYROID_GLAND" = df_data_6),
          ancestry = "EUR"
        )
        fwrite(as.data.frame(rg_res$rg), paste0(ff,"_THYROID_GLAND_rg_results.csv"))
        
        fwrite(as.data.frame(rg_res$h2), paste0(ff,"_THYROID_GLAND_h2_results.csv"))
      },error=function(x){
        NULL
      })
      
      
      
      
      
      
    }

    }
   
