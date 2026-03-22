aF='exp到finngen_R12_C3_THYROID_GLAND_EXALLC.gzbiaozhun.gz的mr'
aV='exp到ebi-a-GCST90018929.vcf.gz_biaozhun.gz的mr'
outfile='Thyroid cancer'


trans=function(variable,colname){
  ifelse(is.na(variable[[paste0('Inverse variance weighted_',colname)]]),
         variable[[paste0('Wald ratio_',colname)]],variable[[paste0('Inverse variance weighted_',colname)]])
}
setwd(file.path('PATH_TO_LOCAL_FILE'))
find=fread(paste0('./',aF,'/all_results_combined.csv'))
find$Exposure=sub('.csv','',find$exp.file)
find$Outcome=outfile
find$nSNPs=find$nSNP
find$Beta=trans(find,"BETA")
find$SE=trans(find,"SE")
find$Pval=trans(find,"P_value")
find$OR=trans(find,"OR")
find$Step='Discovery cohort'
find$P_FDR=find$fdr_adjusted_p_value
find=find[,.(Exposure,Outcome,nSNPs,Beta,OR,SE,Pval,P_FDR,Step)]
writexl::write_xlsx(find,paste0(outfile,'_Discovery cohort.xlsx'))
find=find[find$P_FDR<0.05,]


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
validate=validate[validate$P_FDR<0.05,]

library(ggVennDiagram)
library(tidyverse)

gene_list <-list(   `Validation cohort` =validate$Exposure,`Discovery cohort`=find$Exposure     )
venn <-Venn(gene_list)
plot_shapes() #显示所有可用的shapes
data <-ggVennDiagram::process_data(venn) #选择shape301
locat_text=venn_setlabel(data)
locat_text$X=5
locat_text$Y=c(-3,7)
ggplot() + #1. region count layer
  geom_polygon(aes(X, Y, fill = count, group = id),       data =venn_regionedge(data)) + #2. set edge 
  geom_path(aes(X, Y, color = id, group = id),      data =venn_setedge(data),      linewidth =2,
            show.legend = FALSE) + #3. set label 
  geom_text(aes(X, Y, label = name),      
            data =locat_text) + #4. region label 
  geom_text(aes(X, Y, label = label),      
            data =venn_regionlabel(data) |>mutate(label =paste0(count,"\n",round(count/sum(count),2)*100,"%"))) +scale_fill_gradient(name ="Number of\ninteractions", low ="white", high ="#C92027") +scale_color_manual(values =c("#91C73E","#00B4C8","#F16922"),) +coord_equal() +theme_void()
ggsave(paste0(outfile,"_Discovery_Validation_venn.pdf"), width =4, height =4, device ="pdf")
