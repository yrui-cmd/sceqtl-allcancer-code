library(data.table)
cv=lapply(list.files('PATH_TO_LOCAL_FILE',pattern ='_rg_results.csv',full.names = T ), function(x){
  vm=fread(x)
  vm$id=basename(x)
  return(vm)
})
cv=rbindlist(cv,fill=TRUE)
cv$id=sub('_buildGRCh37.tsv.gz_THYROID_GLAND_rg_results.csv','',cv$id)
setwd("PATH_TO_PROJECT_ROOT")

cankao=fread('PATH_TO_LOCAL_FILE')
cankao$phenocode=cankao$accessionId

cv=merge(cv,cankao,by.x='id',by.y = 'phenocode')
cv=cv[!is.na(cv$rg),]
cv=cv[,c('id','reportedTrait', 'trait2'      ,    'rg' ,    'rg_se'    ,     'rg_p')]
cv=cv[cv$rg<=1 & cv$rg>=-1,]
cv$fdr=p.adjust(cv$rg_p,method = 'BH')
cv=cv[cv$fdr<0.05,]

fwrite(cv,'THYROID_LDSC.csv')

setwd("PATH_TO_PROJECT_ROOT")
vb=list.files()
gene=fread('PATH_TO_LOCAL_FILE')
gene=gene[gene$Step=="meta"  ,]
gene=gene[gene$Pval<0.05 ,]
paste0(gene$Exposure,'.csv')
length(unique(paste0(gene$Exposure,'.csv')))

sum(vb %in% paste0(gene$Exposure,'.csv'))












disease='THYROID'









fk=paste0(cv$id,'_buildGRCh37.tsv.gz')
for ( exposure_file in fk){
  # 设置路径
  outcome_path <- 'PATH_TO_LOCAL_FILE'
  save_path1 <- 'PATH_TO_LOCAL_FILE'
  
  
  chuli_path <- paste0(save_path1, "\\")
  outcome_file=exposure_file
  exposure_path=outcome_path
  # 读取第一个结局变量文件
  library(data.table)
  exposure_path1 <- list.files(exposure_path, full.names = TRUE)
  if (length(exposure_path1) == 0) {
    stop("没有找到暴露变量文件，请检查路径：", exposure_path)
  }
  outcome_file1 <- fread(exposure_path1[1])
  print(head(outcome_file1, 3))
  print(paste("暴露文件的文件列名为：", colnames(outcome_file1)))
  # 加载必要的包
  library(data.table)
  library(TwoSampleMR)
  library(tidyverse)
  library(dplyr)
  library(rlang)
  library(furrr)
  
  # 创建目录函数
  create_directory_structure <- function(base_path, suffix) {
    save_path4 <- file.path(base_path, "结果")
    if (!dir.exists(save_path4)) {
      dir.create(save_path4, showWarnings = FALSE)
    }
    save_path0 <- file.path(save_path4, paste0( suffix))
    if (!dir.exists(save_path0)) {
      dir.create(save_path0, showWarnings = FALSE)
    }
    subfolders <- c("dat", "mr", "figure", "多效性", "异质性", "MR_presso")
    for (folder in subfolders) {
      folder_path <- file.path(save_path0, folder)
      if (!dir.exists(folder_path)) {
        dir.create(folder_path, showWarnings = FALSE)
        message(paste("成功创建文件夹:", folder_path))
      }
    }
    return(save_path0)
  }
  
  save_path0 <- create_directory_structure(save_path1, paste0(disease))
  
  plan(multisession, workers = 6)
  
  
  
  # 安全读取文件
  safe_read_file <- function(file_path) {
    tryCatch({
      data <- fread(file_path)
      return(data)
    }, error = function(e) {
      message("读取文件失败：", file_path, " 错误信息：", e$message)
      return(NULL)
    })
  }
  
  
  ################################### 设置变量
  pval_exposure <- "pval"
  snp_exposure <- "RSID"
  beta_exposure <- "beta"
  se_exposure <- "se"
  eaf_exposure <- "eaf"
  effect_allele_exposure <- "effect_allele"
  
  
  
  
  setwd(outcome_path)
  snps=lapply( paste0(gene$Exposure,'.csv'),fread)
  outcome <- safe_read_file(paste0(chuli_path,"\\",outcome_file))
  snps=rbindlist(snps,fill = T)
  outcomefilte=outcome[outcome$variant_id %in% snps[[snp_exposure]],]
  
  
  
  
  setwd(exposure_path)
  exposures <-  paste0(gene$Exposure,'.csv')
  outcome1111=exposures[1]
  # 定义处理中介变量函数
  process_outcome <- function(outcome1111) {
    ss <- list.files(file.path(save_path0, "mr"), pattern = ".csv$")
    result_file <- paste0(outcome1111, "-----", outcome_file, "-----table.MRresult.csv")
    
    if (!result_file %in% ss) {
      exposure_path_file <- file.path(exposure_path, outcome1111)
      if (file.exists(exposure_path_file)) {
        outcome <- outcomefilte
        if (!is.null(outcome)) {
          exp <- safe_read_file(file.path(exposure_path, outcome1111))
          if (!is.null(exp)) {
            exp$outcome_file <- rep(outcome1111, nrow(exp))
            exp <- format_data(
              as.data.frame(exp),
              type = "exposure",
              header = TRUE,
              phenotype_col = "outcome_file",
              snp_col = snp_exposure,
              beta_col = beta_exposure,
              se_col = se_exposure,
              eaf_col = eaf_exposure,
              effect_allele_col = effect_allele_exposure,
              pval_col = pval_exposure)
            if (!is.null(exp) && nrow(exp)!=0) {
              outcome <- as.data.frame(outcome)
              exp <- as.data.frame(exp)
              
              out <-outcome[outcome$variant_id %in% exp$SNP,]
              if (!is.null(out) && nrow(out) != 0) {
                out$outcome11 <- rep(outcome_file, nrow(out))
                
                out <- format_data(as.data.frame(out), 
                                   type = "outcome",
                                   phenotype_col = "outcome11",
                                   pval_col = "p_value",
                                   snp_col = "variant_id",
                                   beta_col = "beta",
                                   se_col = "standard_error",
                                   eaf_col = "effect_allele_frequency",
                                   effect_allele_col = "effect_allele",
                                   other_allele_col = "other_allele")
                dat <- TwoSampleMR::harmonise_data(exposure_dat = exp, outcome_dat = out,action = 1)
                
                dat$F <- (dat$beta.exposure/dat$se.exposure)^2
                dat <- dat[dat$F > 10, ]
                dat <- dat[dat$pval.outcome >= 5e-5, ]
                if (!is.null(dat) && nrow(dat) != 0) {
                  
                  write.csv(dat, file.path(save_path0, "dat", paste0(outcome1111, "-", outcome_file, "dat.csv")))
                  res <- mr(dat)
                  
                  
                  if (!is.null(res) && nrow(res) != 0) {
                    res <- generate_odds_ratios(res)
                    write.csv(res, file = file.path(save_path0, "mr", result_file), row.names = FALSE)
                    
                  }
                }
              }
            }
          }
        }
      }
    }
  }
  # 并行处理每个中介变量文件
  future_map(exposures, process_outcome)
  print("中介变量处理完成")
  
  
  
}






