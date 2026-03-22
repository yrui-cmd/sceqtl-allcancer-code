
# 设置路径
outcome_path <- 'PATH_TO_LOCAL_FILE'
save_path1 <- 'PATH_TO_LOCAL_FILE'
exposure_file <-'ukb-b-20145.vcf.gz_biaozhun.gz'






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

save_path0 <- create_directory_structure(save_path1, paste0(basename(exposure_path),'到',outcome_file,'的mr'))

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





snps=lapply(list.files(exposure_path,full.names = T),fread)
outcome <- safe_read_file(paste0(chuli_path,"\\",outcome_file))
snps=rbindlist(snps,fill = T)
outcomefilte=outcome[outcome$SNP %in% snps[[snp_exposure]],]




setwd(exposure_path)
exposures <- list.files()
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
            
            out <-outcome[outcome$SNP %in% exp$SNP,]
            if (!is.null(out) && nrow(out) != 0) {
              out$outcome11 <- rep(outcome_file, nrow(out))
              
              out <- format_data(as.data.frame(out), 
                                 type = "outcome",
                                 phenotype_col = "outcome11",
                                 pval_col = "p",
                                 snp_col = "SNP",
                                 beta_col = "b",
                                 se_col = "se",
                                 eaf_col = "eaf",
                                 effect_allele_col = "alt",
                                 other_allele_col = "ref")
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










library(furrr)
library(data.table)
library(tidyverse)

# 设置基础目录路径
file.p1 <-save_path0


# 安全读取文件
safe_read_file <- function(file_path) {
  tryCatch({
    retu <- fread(file_path)
    return(retu)
  }, error = function(e) {
    message("读取文件失败：", file_path, " 错误信息：", e$message)
    retu <- data.frame(method = c())
    return(retu)
  })
}

# 提取指定方法的数据
extract_method_data <- function(method_name, retu, t) {
  if (method_name %in% retu$method) {
    shortage <- filter(retu, method == method_name)
    t[[paste0(method_name, "_BETA")]] <- shortage$b[1]
    t[[paste0(method_name, "_BETA_95low")]] <- shortage$lo_ci[1]
    t[[paste0(method_name, "_BETA_95up")]] <- shortage$up_ci[1]
    t[[paste0(method_name, "_OR")]] <- as.numeric(shortage$or[1])
    t[[paste0(method_name, "_OR_95low")]] <- as.numeric(shortage$or_lci95[1])
    t[[paste0(method_name, "_OR_95up")]] <- as.numeric(shortage$or_uci95[1])
    t[[paste0(method_name, "_SE")]] <- shortage$se[1]
    t$nSNP <- shortage$nsnp[1]
    t$exposure <- shortage$exposure[1]
    t$outcome <- shortage$outcome[1]
    t[[paste0(method_name, "_P_value")]] <- shortage$pval[1]
  }
  return(t)
}

# 初始化列为NA
initialize_na_columns <- function(method_name, t) {
  t[[paste0(method_name, "_BETA")]] <- NA
  t[[paste0(method_name, "_BETA_95low")]] <- NA
  t[[paste0(method_name, "_BETA_95up")]] <- NA
  t[[paste0(method_name, "_OR")]] <- NA
  t[[paste0(method_name, "_OR_95low")]] <- NA
  t[[paste0(method_name, "_OR_95up")]] <- NA
  t[[paste0(method_name, "_SE")]] <- NA
  t[[paste0(method_name, "_P_value")]] <- NA
  return(t)
}

setwd(file.p1)

# 定义路径
MR_res_path <- paste0(file.p1, "/mr")
MR_presso_path <- paste0(file.p1, "/MR_presso")
pleio_path <- paste0(file.p1, "/多效性")
heterogeneity_path <- paste0(file.p1, "/异质性")

# 从文件名中提取exposure和outcome
ids <- list.files(MR_res_path)
exposure1 <- strsplit(ids, "-----") %>% map_chr(1)
outcome1 <- strsplit(ids, "-----") %>% map_chr(2)

# 处理数据的函数
process_data <- function(exposure_file11, outcome222) {
  MR_res_pathway <- paste0(MR_res_path, "/", exposure_file11, "-----", outcome222, "-----table.MRresult.csv")
  pleio_pathway <- paste0(pleio_path, "/", exposure_file11, "-", outcome222, ".pleio.csv")
  MR_presso_pathway <- paste0(MR_presso_path, "/", exposure_file11, "-", outcome222, "presso.txt")
  heterogeneity_pathway <- paste0(heterogeneity_path, "/", exposure_file11, "-", outcome222, ".table.heterogeneity.csv")
  
  retu <- safe_read_file(MR_res_pathway)
  t <- data.frame(exp.file = exposure_file11, out.file = outcome222)
  
  methods <- c("Inverse variance weighted", "Weighted median", "MR Egger", "Simple mode", "Weighted mode", "Wald ratio")
  for (method in methods) {
    t <- initialize_na_columns(method, t)
  }
  
  t$nSNP <- NA
  t$exposure <- NA
  t$outcome <- NA
  
  if ("method" %in% colnames(retu)) {
    for (method in methods) {
      message("正在处理方法：", method)
      t <- extract_method_data(method, retu, t)
    }
  }
  
  ple <- safe_read_file(pleio_pathway)
  t$pleio.egger_intercept <- NA
  t$pleio.se <- NA
  t$pleio.pval <- NA
  
  if ("egger_intercept" %in% colnames(ple)) {
    t$pleio.egger_intercept <- ple$egger_intercept[1]
  }
  if ("se" %in% colnames(ple)) {
    t$pleio.se <- ple$se[1]
  }
  if ("pval" %in% colnames(ple)) {
    t$pleio.pval <- ple$pval[1]
  }
  
  MR_pre <- safe_read_file(MR_presso_pathway)
  t$MR_presso_pval <- NA
  
  # 检查MR-PRESSO结果的结构并提取P值
  if (!is.null(MR_pre)) {
    
    index <- which(MR_pre$MR == "results`$`Global")
    index <- index[which.max(index)]
    
    # 查找 'Test`$Pvalue' 下一行的数值
    pval <- MR_pre$MR[index + 1]
    
    t$MR_presso_pval <- pval
    
  }
  
  heter <- safe_read_file(heterogeneity_pathway)
  t$Heter_MR_egger_Q <- NA
  t$Heter_MR_egger_Q_df <- NA
  t$Heter_MR_egger_Q_pval <- NA
  t$Heter_IVW_Q <- NA
  t$Heter_IVW_Q_df <- NA
  t$Heter_IVW_Q_pval <- NA
  
  if ("method" %in% colnames(heter)) {
    if ("MR Egger" %in% heter$method) {
      shortage <- filter(heter, method == "MR Egger")
      t$Heter_MR_egger_Q <- shortage$Q[1]
      t$Heter_MR_egger_Q_df <- shortage$Q_df[1]
      t$Heter_MR_egger_Q_pval <- shortage$Q_pval[1]
    }
    if ("Inverse variance weighted" %in% heter$method) {
      shortage <- filter(heter, method == "Inverse variance weighted")
      t$Heter_IVW_Q <- shortage$Q[1]
      t$Heter_IVW_Q_df <- shortage$Q_df[1]
      t$Heter_IVW_Q_pval <- shortage$Q_pval[1]
    }
  }
  dir.create(file.path(file.p1, "storage"), showWarnings = FALSE, recursive = TRUE)
  # 将结果写入CSV文件
  output_file <- paste0(file.p1, "//storage//", exposure_file11, "-----", outcome222, "res_all.csv")
  fwrite(t, output_file)
  
  return(t)
}

plan(multisession, workers = 3)
results <- future_map2_dfr(exposure1, outcome1, process_data)

# 将所有结果合并到一个CSV文件中
final_output_file <- paste0(file.p1, "//all_results_combined.csv")
results$p=ifelse(is.na(results$`Inverse variance weighted_P_value`),results$`Wald ratio_P_value`,results$`Inverse variance weighted_P_value`)
results$fdr_adjusted_p_value <- p.adjust(results$p, method = "fdr")
fwrite(results, final_output_file)

