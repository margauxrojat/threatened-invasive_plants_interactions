# Cross validation traits / JSDMs ####

## librairies ####
library(ggplot2)
library(brms)

## load data ####
trait_dist <- read.csv("data/data_trait_distances_55_sp.csv")
trait_dist$pairs <- paste(trait_dist$IAS, trait_dist$TES)

res_cor <- read.csv("outputs/outputs_JSDMs_res_env_cor_TES_IAS_pairs.csv")
res_cor$pairs <- paste(res_cor$sp1, res_cor$sp2)

ias_tes <- merge(trait_dist, res_cor[, c("res_cor", "pairs")], by = "pairs", all.x = T)
rm(trait_dist, res_cor)

### run GLMs and GLMMs ####
## hierarchical distance

mod_h  <- brm(formula = ((res_cor+1)/2) ~ dist_hmax_h_sc + dist_seedmass_h_sc + dist_sla_h_sc,
              data = ias_tes, family = "Beta", cores = 2,
              silent = 2, refresh = 0)

mod_h_ias  <- brm(formula = ((res_cor+1)/2) ~ dist_hmax_h_sc + dist_seedmass_h_sc + dist_sla_h_sc + (1|IAS),
                    data = ias_tes, family = "Beta", cores = 2,
                    silent = 2, refresh = 0)
mod_h_tes  <- brm(formula = ((res_cor+1)/2) ~ dist_hmax_h_sc + dist_seedmass_h_sc + dist_sla_h_sc + (1|TES),
                        data = ias_tes, family = "Beta", cores = 2,
                        silent = 2, refresh = 0)

## absolute distance
mod_a  <- brm(formula = ((res_cor+1)/2) ~ dist_hmax_a_sc + dist_seedmass_a_sc + dist_sla_a_sc,
              data = ias_tes, family = "Beta", cores = 2,
              silent = 2, refresh = 0)

mod_a_ias  <- brm(formula = ((res_cor+1)/2) ~ dist_hmax_a_sc + dist_seedmass_a_sc + dist_sla_a_sc + (1|IAS),
                    data = ias_tes, family = "Beta", cores = 2,
                    silent = 2, refresh = 0)
mod_a_tes  <- brm(formula = ((res_cor+1)/2) ~ dist_hmax_a_sc + dist_seedmass_a_sc + dist_sla_a_sc + (1|TES),
                        data = ias_tes, family = "Beta", cores = 2,
                        silent = 2, refresh = 0)

## Gower's distance
mod_gower  <- brm(formula = ((res_cor+1)/2) ~ gower_log_sc,
                  data = ias_tes, family = "Beta", cores = 2,
                  silent = 2, refresh = 0)

mod_gower_ias  <- brm(formula = ((res_cor+1)/2) ~ gower_log_sc + (1|IAS),
                        data = ias_tes, family = "Beta", cores = 2,
                        silent = 2, refresh = 0)
mod_gower_tes  <- brm(formula = ((res_cor+1)/2) ~ gower_log_sc + (1|TES),
                            data = ias_tes, family = "Beta", cores = 2,
                            silent = 2, refresh = 0)

mod_a_ias <- mod_a_mixte
mod_a_tes <- mod_a_mixte_tet
mod_gower_ias <- mod_gower_mixte
mod_gower_tes <- mod_gower_mixte_tet

## save models

save(mod_h, mod_h_ias, mod_h_tes, 
     mod_a, mod_a_ias, mod_a_tes, 
     mod_gower, mod_gower_ias, mod_gower_tes, 
     file= "outputs/models/models_jsdms_traits.RData")


## extract results ####

vecmod <- c("mod_h", "mod_h_ias", "mod_h_tes", 
            "mod_a", "mod_a_ias", "mod_a_tes", 
            "mod_gower", "mod_gower_ias", "mod_gower_tes")

listmod <- list(mod_h, mod_h_ias, mod_h_tes, 
                mod_a, mod_a_ias, mod_a_tes, 
                mod_gower, mod_gower_ias, mod_gower_tes)

res_fixef <- data.frame(mod = NA,
                        type_dist = NA,
                        variable = NA,
                        coef = NA,
                        IC25 = NA,
                        IC975 = NA)


for (i in 1:length(listmod)){
  for (n in 2:nrow(brms::fixef(listmod[[i]]))){
    
    tmp <- data.frame(mod = vecmod[i],
                      type_dist = stringr::str_split(vecmod[i], pattern = "_")[[1]][2],
                      variable = row.names(brms::fixef(listmod[[i]]))[n],
                      coef = brms::fixef(listmod[[i]])[n, "Estimate"],
                      IC25 = brms::fixef(listmod[[i]])[n, "Q2.5"],
                      IC975 = brms::fixef(listmod[[i]])[n, "Q97.5"])
    
    res_fixef <- rbind(res_fixef, tmp)
    
  }
  
}

res_fixef <- res_fixef[2:nrow(res_fixef),]

res_fixef$mod <- factor(res_fixef$mod, levels = c("mod_h", "mod_h_ias", "mod_h_tes", 
                                              "mod_a", "mod_a_ias", "mod_a_tes", 
                                              "mod_gower", "mod_gower_ias", "mod_gower_tes"))


res_fixef[res_fixef$mod %in% c(
  "mod_gower",
  "mod_a",
  "mod_h"
), "type_random"] <- "No random"
res_fixef[res_fixef$mod %in% c(
  "mod_gower_ias",
  "mod_a_ias",
  "mod_h_ias"
), "type_random"] <- "IAS as random"
res_fixef[res_fixef$mod %in% c(
  "mod_gower_tes",
  "mod_a_tes",
  "mod_h_tes"
), "type_random"] <- "TES as random"

res_fixef[res_fixef$type_dist == "gower", "type_dist"] <- "Gower"
res_fixef[res_fixef$type_dist == "h", "type_dist"] <- "Hierarchical distance"
res_fixef[res_fixef$type_dist == "a", "type_dist"] <- "Absolute distance"

res_fixef$type_dist <- factor(x = res_fixef$type_dist, levels = c("Gower", "Absolute distance", "Hierarchical distance"))

res_fixef[res_fixef$variable %in% c("gower_log_sc"), "trait"] <- "Gower"
res_fixef[res_fixef$variable %in% c("dist_hmax_a_sc", "dist_hmax_h_sc"), "trait"] <- "Hmax"
res_fixef[res_fixef$variable %in% c("dist_seedmass_a_sc", "dist_seedmass_h_sc"), "trait"] <- "seedmass"
res_fixef[res_fixef$variable %in% c("dist_sla_a_sc", "dist_sla_h_sc"), "trait"] <- "sla"

##save results
write.csv(res_fixef, "outputs/outputs_models_jsdms_traits.csv", row.names = F)

