# Cross validation expert knowledge / JSDMs ####

## librairies ####
library(stringr)
library(brms)

## load data ####
ias_tes <- read.csv("outputs/outputs_JSDMs_res_env_cor_TES_IAS_pairs.csv")
ias_tes$pairs <- paste(ias_tes$sp1, ias_tes$sp2)

## Expert-based antagonistic status ####
antago <- read.csv("raw_data/data_experts.csv")
antago$pairs <-paste(antago$tax_id_IAS, antago$tax_id_TES)

# assign antagonistic status (0 for antagonistic, 1 for non-antagonistic)
ias_tes[ias_tes$pairs %in% antago$pairs, "antagonistic"] <- 0
ias_tes[is.na(ias_tes$antagonistic), "antagonistic"] <- 1

## run GLMs  ####

antago_jsdms_all <- brm(formula = antagonistic ~ res_cor,
                            data = ias_tes, family = "bernoulli", cores = 2,
                            silent = 2, refresh = 0)

antago_jsdms_neg <- brm(formula = antagonistic ~ res_cor,
                                data = ias_tes[ias_tes$res_cor <= 0,], family = "bernoulli", cores = 2,
                                silent = 2, refresh = 0)

antago_jsdms_pos <- brm(formula = antagonistic ~ res_cor,
                                data = ias_tes[ias_tes$res_cor > 0,], family = "bernoulli", cores = 2,
                                silent = 2, refresh = 0)

save(antago_jsdms_all, antago_jsdms_neg, antago_jsdms_pos, file = "outputs/models/models_antago_jsdms.RData")

## extract results ####

vecmod <- c("antago_jsdms_all", "antago_jsdms_neg", "antago_jsdms_pos")
listmod <- list(antago_jsdms_all, antago_jsdms_neg, antago_jsdms_pos)

res_fixef <- data.frame(mod = NA,
                      variable = NA,
                      coef = NA,
                      IC25 = NA,
                      IC975 = NA)


for (i in 1:length(listmod)){
  for (n in 2:nrow(brms::fixef(listmod[[i]]))){
    
    tmp <- data.frame(mod = vecmod[i],
                      variable = row.names(brms::fixef(listmod[[i]]))[n],
                      coef = brms::fixef(listmod[[i]])[n, "Estimate"],
                      IC25 = brms::fixef(listmod[[i]])[n, "Q2.5"],
                      IC975 = brms::fixef(listmod[[i]])[n, "Q97.5"])
    
    res_fixef <- rbind(res_fixef, tmp)
  }
}
res_fixef <- na.omit(res_fixef)


##save results
write.csv(res_fixef, "outputs/outputs_models_antago_jsdms.csv", row.names = F)


