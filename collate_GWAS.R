library(tidyverse)
library(foreach)
library(data.table)
library(magrittr)


phenos=c(
"GWAS_out_emerged_diff",
"GWAS_out_mort_diff",
"GWAS_out_para_emerged_G486",
"GWAS_out_para_emerged_Lb17",
"GWAS_out_residual_mortality_mean_G486",
"GWAS_out_residual_mortality_mean_Lb17"
)


all_GWAS_out = 
foreach(i=phenos, 
.combine = "rbind")%do%{
message(i)
root <- paste(i, "/", sep = "" )
fils <- system(paste("ls ", i, sep = "" ), intern = T)

inner=foreach(j=fils, 
.combine = "rbind")%do%{
message(j)
tmp <- fread(paste(root,j,sep=""))
tmp %<>% mutate(phenotype = i)
}
inner %>% group_by(CHR) %>% arrange(POS) -> outer
return(outer)
}

save(all_GWAS_out, file = "all_GWAS_out.Rdata")
