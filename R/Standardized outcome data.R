pik="PATH_TO_LOCAL_FILE" 
library(VariantAnnotation)
library(gwasglue)
for (file1 in c('ieu-b-4809.vcf.gz','ebi-a-GCST90018841.vcf.gz','ukb-b-20145.vcf.gz')){
  setwd(pik)
  data0 <- readVcf(file1)
  data1 <- gwasvcf_to_TwoSampleMR(vcf=data0)
  data1$b=data1$beta.exposure
  data1$se=data1$se.exposure
  data1$p=data1$pval.exposure
  data1$alt=data1$effect_allele.exposure
  data1$ref=data1$other_allele.exposure
  data1$eaf=data1$eaf.exposure
  library(data.table)
  fwrite(data1,paste0(file1,"_biaozhun.gz"))
}


