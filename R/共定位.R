setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 3)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=24270  /(24270+222078)
outcome1='finngen_R12_C3_BREAST_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
 
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}





abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))





###


setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 4)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=878  /(878+222078)
outcome1='finngen_R12_C3_CERVIX_UTERI_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
  
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}




library(scales)

abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))















####


setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 5)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=4478  /(4478+378749)
outcome1='finngen_R12_C3_COLON_ADENO_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
  
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}




library(scales)

abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))


















######

setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 5)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=4478  /(4478+378749)
outcome1='finngen_R12_C3_COLON_ADENO_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
  
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}




library(scales)

abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))














######

setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 6)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=20368  /(20368+156671)
outcome1='finngen_R12_C3_PROSTATE_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
  
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}




library(scales)

abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))















######

setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 7)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=2296  /(2296+378749
)
outcome1='finngen_R12_C3_STOMACH_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
  
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}




library(scales)

abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))
























######

setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 10)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=1277  /(1277+378749

)
outcome1='finngen_R12_C3_OESOPHAGUS_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
  
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}




library(scales)

abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))













######

setwd("PATH_TO_PROJECT_ROOT")
HF_disc=openxlsx::read.xlsx('PATH_TO_LOCAL_FILE',sheet = 11)
colnames(HF_disc)=HF_disc[1,]
HF_disc=HF_disc[-1,]
HF_disc$id=paste0(HF_disc$`Gene Symble`,'_',HF_disc$Cell)


library(tidyverse)


path='PATH_TO_LOCAL_FILE'
setwd(path)
p=4844  /(4844+378749

)
outcome1='finngen_R12_C3_RECTUM_EXALLC.gzbiaozhun.gz'

outcome=fread(outcome1)

outcome_df <- outcome %>%
  dplyr::rename("snp" = "SNP") %>%
  dplyr::mutate(varbeta = se^2) %>%
  dplyr::select(snp, beta, varbeta, pval)
outcome_df=outcome_df[!duplicated(outcome_df$snp)]
outcome <- as.list(outcome_df)
outcome$type <- "cc"
outcome$s    <- p #manual: add proportion of cases in outcome population



pp_df_abf <- data.frame(
  cell= character(),
  Gene     = character(),
  PP_H0    = numeric(),
  PP_H1    = numeric(),
  PP_H2    = numeric(),
  PP_H3    = numeric(),
  PP_H4    = numeric(),
  stringsAsFactors = FALSE
)

setwd(path)
## 3.2 Subset eQTLs for finer cell and matching genes

setwd(path)
library(readxl)

rep_hits=HF_disc
for (cell_type in unique(rep_hits$id)){
  
  
  dataset1K1K <- read_excel("PATH_TO_LOCAL_FILE", col_names = TRUE)
  dataset1K1K$cell=sub('\\/','_',dataset1K1K$cell)
  dataset1K1K$id=paste0(dataset1K1K$phenotype,'_',dataset1K1K$cell)
  
  eqtl_df <- dataset1K1K %>% filter(id == cell_type)
  # manual: set cell_type (`"B IN", "B Mem", #"CD4 ET", "CD4 NC", "CD4 SOX4", "CD8 ET", 
  #"CD8 NC", "CD8 S100B", "DC", "Mono C", "Mono NC", "NK", "NK R", "Plasma")
  
  eqtl_df$varbeta <- eqtl_df$se^2
  eqtl_df$MAF <- ifelse(eqtl_df$eaf>0.05,1-eqtl_df$eaf,eqtl_df$eaf) #MAF values of SNPs can be obtained from Ensembl
  eqtl_df <- eqtl_df %>%
    rename("gene" = "phenotype", "snp" = "RSID", "position" = "pos")
  
  
  ## 3.3a Colocalization using coloc.abf
  library(coloc)
  
  # Get unique gene values
  unique_genes <- unique(eqtl_df$gene)
  
  
  
  
  for (gene in unique_genes) {
    tryCatch({
      # Subset dataframe for the current gene and convert to list
      gene_subset_df <- eqtl_df[eqtl_df$gene == gene, ]          # 先取子集 (data.frame / tibble)
      gene_subset_df <- gene_subset_df[!duplicated(gene_subset_df$snp), ]  # 去重
      gene_subset    <- as.list(gene_subset_df)                  # 最后转 list
      cell_type=strsplit(cell_type,split = "_")[[1]][2]
      # Add scalars to the list
      gene_subset$type <- "quant"
      gene_subset$N=982
      
      
      # Run colocalization analysis using coloc.abf()
      coloc_result <- coloc.abf(gene_subset, outcome, MAF = NULL,
                                p1 = 1e-04, p2 = 1e-04, p12 = 1e-05)
      
      
      
      pp_h0 <-  as.data.frame(t(as.data.frame(coloc_result$summary))) $PP.H0.abf
      pp_h1 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H1.abf
      pp_h2 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H2.abf
      pp_h3 <- as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H3.abf
      pp_h4 <-  as.data.frame(t(as.data.frame(coloc_result$summary)))$PP.H4.abf
      
      # Create a row for the current gene in the pp_df_abf dataframe
      gene_row <- data.frame(
        cell=cell_type,
        Gene  = gene,
        PP_H0 = pp_h0,
        PP_H1 = pp_h1,
        PP_H2 = pp_h2,
        PP_H3 = pp_h3,
        PP_H4 = pp_h4,
        stringsAsFactors = FALSE
      )
      
      # Append the gene_row to the pp_df_abf dataframe
      pp_df_abf <- rbind(pp_df_abf, gene_row)
    },error=function(x){
      NULL
    })
    
  }
  
}




library(scales)

abf=pp_df_abf
abf$Outcome=HF_disc$Outcome[1]
abf=abf[,c('cell'    ,     'Gene'   , 'Outcome'   ,  'PP_H0'     , 'PP_H1'    ,     'PP_H2'      ,  'PP_H3'    ,  'PP_H4')]
for (coll in colnames(abf)[4:8]){
  abf[, coll] <- percent(abf[, coll], accuracy = 0.01)  # 保留两位小数
}

fwrite(abf, paste0(outcome1,"共定位.csv"))

