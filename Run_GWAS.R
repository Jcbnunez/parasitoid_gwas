### libraries
library(GMMAT)
library(data.table)
library(tidyverse)
library(foreach)
library(SeqArray)
library(SeqVarTools)
library(magrittr)
library(forcats)
library(doMC)

###
args = commandArgs(trailingOnly=TRUE)
#create job id from array
ith = as.numeric(args[1])

###
#load grm
path_toGRM.Aug="/netfiles/nunezlab/D_melanogaster_resources/Datasets/DGRP2/GWAS_files/GRM.Aug"
grm = readRDS(path_toGRM.Aug)

#load wolbachia
wolb <- fread("/netfiles/nunezlab/D_melanogaster_resources/Datasets/DGRP2/wolbachia.status.txt")
inv <- fread("/netfiles/nunezlab/D_melanogaster_resources/Datasets/DGRP2/Inversion.status.txt")
names(wolb)[1] = "Line"
names(inv)[1] = "Line"


#load in our phenotype file 
path_to_phenotable = "/netfiles/nunezlab/D_melanogaster_resources/Datasets/2025.BenCamber_GWAS/dgrp_results_9.24.2025.new.csv"
phenotable = fread(path_to_phenotable)
phenotable %<>%
  mutate(Line = paste("line",strain, sep = "_"))

### Join
phenotable %>% 
  full_join(wolb) %>% 
  full_join(inv) ->
  phenotable


#fix and curate the ral ids
dt = phenotable %>% 
  dplyr::rename("ral_id" = Line) %>% 
  mutate(ral_id = gsub("DGRP", "line", ral_id)) %>%
  mutate(WolbNum = case_when(Infection_Status == "y" ~ 1,
                             Infection_Status == "n" ~ 0
  ))

### Some sanity check
##phenotable %>%
##  filter(!is.na(para_emerged_Lb17)) %>% 
##  ggplot(aes(
##    x=fct_reorder(Line, para_emerged_Lb17),
##    y=para_emerged_Lb17
##  )) +
##  geom_point() +
##  coord_flip() + theme_classic() ->
##  plot1
##ggsave(plot1, file = "plot1.pdf")
##
##phenotable %>%
##  filter(!is.na(para_emerged_Lb17)) %>% 
##  ggplot(aes(
##    x=as.factor(WolbNum),
##    y=para_emerged_Lb17
##  )) +
##  geom_boxplot() +
##  theme_classic() ->
##  plot2
##ggsave(plot2, file = "plot2.pdf")
##
##phenotable %>%
##  filter(!is.na(para_emerged_Lb17)) %>% 
##  t.test(para_emerged_Lb17~as.factor(WolbNum), data = .)
##
##phenotable %>%
##  filter(!is.na(para_emerged_Lb17)) %>% 
##  ggplot(aes(
##    x=`In(2L)t`,
##    y=para_emerged_Lb17
##  )) +
##  geom_boxplot() + geom_point() +
##  theme_classic() ->
##  plot3
##ggsave(plot3, file = "plot3.pdf")
##
##
##  lm(para_emerged_Lb17~as.factor(WolbNum)+`In(2L)t`+`In(2R)NS`,
##     data = filter(phenotable, !is.na(para_emerged_Lb17)) ) %>% 
##    anova
##

#####calibrate the GRM such that it only includes the lines used in the experiment
dt %<>%
  filter(!is.na(para_emerged_Lb17))

grm_Set = grm[dt$ral_id,dt$ral_id]


#### bring in the genetic data
ingds = "/netfiles/nunezlab/D_melanogaster_resources/Datasets/DGRP2/GWAS_files/dgrp.gds"

genofile <- seqOpen(ingds)
snps.dt <- data.table(chr=seqGetData(genofile, "chromosome"),
                      pos=seqGetData(genofile, "position"),
                      variant.id=seqGetData(genofile, "variant.id"),
                      nAlleles=seqNumAllele(genofile),
                      missing=seqMissing(genofile))

###
###
win.bp = 0.5e6
step.bp = 0.5e6+1


wins <- foreach(chr.i=c("2L","2R","3L","3R","X"),
                .combine="rbind", 
                .errorhandling="remove")%do%{
                  
                  tmp <- snps.dt %>%
                    filter(chr == chr.i)
                  
                  data.table(chr=chr.i,
                             start=seq(from=min(tmp$pos), to=max(tmp$pos)-win.bp, by=step.bp),
                             end=seq(from=min(tmp$pos), to=max(tmp$pos)-win.bp, by=step.bp) + win.bp)
                }

wins[,i:=1:dim(wins)[1]]
####
dim(wins)

win.i = wins[ith]

snps.dt.flt = snps.dt %>% 
  filter(chr == win.i$chr) %>%
  filter(pos >= win.i$start) %>%
  filter(pos <= win.i$end) 

####
#the glmm.score function scores the impact of each snp agains the null model. minor allele frequency and missing data cutoff can be specified to reduce unwanted computation. compututation can also be sped up by specifying the number of snps calculated per batch, and how many cores to use

### create synthestic varoiables
dt %<>%
  mutate(emerged_diff = para_emerged_G486-para_emerged_Lb17,
         mort_diff = residual_mortality_mean_G486-residual_mortality_mean_Lb17,
  )

#run Phenotype 1
#genofile <- seqOpen(ingds)
seqSetFilter(genofile, 
             sample.id = dt$ral_id,
             variant.id = snps.dt.flt$variant.id
)

modelqtl1 <- glmmkin(fixed =  para_emerged_Lb17 ~ WolbNum,   #Wolbachia_Status 
                    data = dt[!is.na(para_emerged_Lb17)], 
                    kins = grm_Set, id = "ral_id",
                    family = binomial(link = "logit"))####
system("mkdir GWAS_out_para_emerged_Lb17")
glmm.score(modelqtl1, infile = genofile, 
           outfile = paste("./GWAS_out_para_emerged_Lb17/batch", win.i$i, "txt" , sep = "."), 
           MAF.range = c(0.05,0.95), 
           miss.cutoff = 0.15, 
           nperbatch = 400, 
           ncores = 5)

#run Phenotype 2
###
genofile <- seqOpen(ingds)
seqSetFilter(genofile, 
             sample.id = dt$ral_id,
             variant.id = snps.dt.flt$variant.id
)

modelqtl2 <- glmmkin(fixed =  para_emerged_G486 ~ WolbNum,   #Wolbachia_Status 
                     data = dt[!is.na(para_emerged_G486)], 
                     kins = grm_Set, id = "ral_id",
                     family = binomial(link = "logit"))

system("mkdir GWAS_out_para_emerged_G486")
glmm.score(modelqtl2, infile = genofile, 
           outfile = paste("./GWAS_out_para_emerged_G486/batch", win.i$i, "txt" , sep = "."), 
           MAF.range = c(0.05,0.95), 
           miss.cutoff = 0.15, 
           nperbatch = 400, 
           ncores = 5)

#run Phenotype 3
###
genofile <- seqOpen(ingds)
seqSetFilter(genofile, 
             sample.id = dt$ral_id,
             variant.id = snps.dt.flt$variant.id
)


modelqtl3 <- glmmkin(fixed =  residual_mortality_mean_Lb17 ~ WolbNum,   #Wolbachia_Status 
                     data = dt[!is.na(residual_mortality_mean_Lb17)], 
                     kins = grm_Set, id = "ral_id",
                     family = binomial(link = "logit"))

system("mkdir GWAS_out_residual_mortality_mean_Lb17")
glmm.score(modelqtl3, infile = genofile, 
           outfile = paste("./GWAS_out_residual_mortality_mean_Lb17/batch", win.i$i, "txt" , sep = "."), 
           MAF.range = c(0.05,0.95), 
           miss.cutoff = 0.15, 
           nperbatch = 400, 
           ncores = 5)

#run Phenotype 4
###
genofile <- seqOpen(ingds)
seqSetFilter(genofile, 
             sample.id = dt$ral_id,
             variant.id = snps.dt.flt$variant.id
)


modelqtl4 <- glmmkin(fixed =  residual_mortality_mean_G486 ~ WolbNum,   #Wolbachia_Status 
                     data = dt[!is.na(residual_mortality_mean_G486)], 
                     kins = grm_Set, id = "ral_id",
                     family = binomial(link = "logit"))

system("mkdir GWAS_out_residual_mortality_mean_G486")
glmm.score(modelqtl4, infile = genofile, 
           outfile = paste("./GWAS_out_residual_mortality_mean_G486/batch", win.i$i, "txt" , sep = "."), 
           MAF.range = c(0.05,0.95), 
           miss.cutoff = 0.15, 
           nperbatch = 400, 
           ncores = 5)

#run Phenotype 5
###
genofile <- seqOpen(ingds)
seqSetFilter(genofile, 
             sample.id = dt$ral_id,
             variant.id = snps.dt.flt$variant.id
)

modelqtl5 <- glmmkin(fixed =  emerged_diff ~ WolbNum,   #Wolbachia_Status 
                     data = dt[!is.na(emerged_diff)], 
                     kins = grm_Set, id = "ral_id",
                     family = gaussian(link = "identity"))

system("mkdir GWAS_out_emerged_diff")
glmm.score(modelqtl5, infile = genofile, 
           outfile = paste("./GWAS_out_emerged_diff/batch", win.i$i, "txt" , sep = "."), 
           MAF.range = c(0.05,0.95), 
           miss.cutoff = 0.15, 
           nperbatch = 400, 
           ncores = 5)

#run Phenotype 6
###
genofile <- seqOpen(ingds)
seqSetFilter(genofile, 
             sample.id = dt$ral_id,
             variant.id = snps.dt.flt$variant.id
)

modelqtl6 <- glmmkin(fixed =  mort_diff ~ WolbNum,   #Wolbachia_Status 
                     data = dt[!is.na(mort_diff)], 
                     kins = grm_Set, id = "ral_id",
                     family = gaussian(link = "identity"))

system("mkdir GWAS_out_mort_diff")
glmm.score(modelqtl6, infile = genofile, 
           outfile = paste("./GWAS_out_mort_diff/batch", win.i$i, "txt" , sep = "."), 
           MAF.range = c(0.05,0.95), 
           miss.cutoff = 0.15, 
           nperbatch = 400, 
           ncores = 5)

