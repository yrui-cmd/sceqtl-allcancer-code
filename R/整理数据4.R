
aV='exp到ukb-b-20145.vcf.gz_biaozhun.gz的mr'
outfile='Colon cancer'


trans=function(variable,colname){
  ifelse(is.na(variable[[paste0('Inverse variance weighted_',colname)]]),
         variable[[paste0('Wald ratio_',colname)]],variable[[paste0('Inverse variance weighted_',colname)]])
}
setwd(file.path('PATH_TO_LOCAL_FILE'))


validate=fread(paste0('./',aV,'/all_results_combined.csv'))
validate$Exposure=sub('.csv','',validate$exp.file)
validate$Outcome=outfile
validate$nSNPs=validate$nSNP
validate$Beta=trans(validate,"BETA")
validate$SE=trans(validate,"SE")
validate$Pval=trans(validate,"P_value")
validate$OR=trans(validate,"OR")
validate$Step='Validation cohort'
validate$P_FDR=validate$fdr_adjusted_p_value
validate=validate[,.(Exposure,Outcome,nSNPs,Beta,OR,SE,Pval,P_FDR,Step)]
writexl::write_xlsx(validate,paste0(outfile,'_Validation cohort.xlsx'))
