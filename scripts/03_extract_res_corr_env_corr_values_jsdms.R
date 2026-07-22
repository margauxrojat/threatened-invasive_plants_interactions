# Extracting correlation matrices obtained from JSDMs ####

# loading JSDM M3 ####
load("outputs/JSDMs/260321_mod_log_ord_lv_v_lambda_10.RData") # mod_log_lv_v_lambda_10
mod_log_lv <- mod_log_lv_v_lambda_10 # change name
rm(mod_log_lv_v_lambda_10)

## extract both residual species correlations and environmental matrices
rescorr <- jSDM::get_residual_cor(mod_log_lv, type = "mean")
cor <- rescorr$cor.mean

envcorr <- jSDM::get_enviro_cor(mod_log_lv, type = "mean")
envcor <- envcorr$cor

rm(rescorr, envcorr)

save(cor, file = "outputs/JSDMs/res_corr_abu_mod_log.RData")
save(envcor, file = "outputs/JSDMs/env_corr_abu_mod_log.RData")


## Generate a summary table for analyses ####
### residual species correlations
tab_res <- data.frame(sp1 = NA,
                      sp2 = NA,
                      res_cor = NA)

for (i in 1:157){
  
  tab <- data.frame(sp1 = colnames(cor)[i],
                    sp2 = names(cor[,i]),
                    res_cor = as.numeric(cor[,i]))
  
  tab_res <- rbind(tab_res, tab)
  
}


### environmental correlations

tab_env <- data.frame(sp1 = NA,
                      sp2 = NA,
                      env_cor = NA)

for (i in 1:157){
  
  tab <- data.frame(sp1 = colnames(envcor)[i],
                    sp2 = names(envcor[,i]),
                    env_cor = as.numeric(envcor[,i]))
  
  tab_env <- rbind(tab_env, tab)
  
}

## merge them together ####

summary <- na.omit(merge(tab_res, tab_env, by = c("sp1", "sp2")))

## add biogeo status for both species ####

spinfo <- read.csv("data/species_information_157_sp.csv")
spinfo <- cbind(spinfo[1], spinfo[1], spinfo[4])
names(spinfo) <- c("sp1", "sp2", "biogeo_status")

summary <- merge(summary, spinfo[c(2,3)], by = "sp2")
summary <- merge(summary, spinfo[c(1,3)], by = "sp1")

names(summary)[5:6] <- c("biogeo_status_sp2", "biogeo_status_sp1")

## save the file ####
write.csv(summary, "outputs/outputs_JSDMs_res_env_cor_all_pairs.csv", row.names = F)

## keep only TES and IAS and save####

ias_tes <- summary[summary$biogeo_status_sp1 == "Invasive alien" & 
                     summary$biogeo_status_sp2 == "Threatened endemic",]
write.csv(ias_tes, "outputs/outputs_JSDMs_res_env_cor_TES_IAS_pairs.csv", row.names = F)
