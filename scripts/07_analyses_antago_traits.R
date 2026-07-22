## Cross validation expert knowledge / traits ####

## librairies ####
library(stringr)
library(brms)

## Load trait data ####
trait_dist <- read.csv("data/data_trait_distances_55_sp.csv")
trait_dist$pairs <- paste(trait_dist$IAS, trait_dist$TES)

## Expert-based antagonistic status ####
antago <- read.csv("raw_data/data_experts.csv")
antago$pairs <-paste(antago$tax_id_IAS, antago$tax_id_TES)

trait_dist[trait_dist$pairs %in% antago$pairs, "antagonistic"] <- 0
trait_dist[is.na(trait_dist$antagonistic), "antagonistic"] <- 1

## run GLMs and GLMMs ####
## Gower's distance

ant_gower <- brm(formula = antagonistic ~ gower_log_sc,
                 data = trait_dist, family = "bernoulli", cores = 2,
                 silent = 2, refresh = 0)

ant_gower_ias  <- brm(formula = antagonistic ~ gower_log_sc + (1|IAS),
                        data = trait_dist, family = "bernoulli", cores = 2,
                        silent = 2, refresh = 0)

ant_gower_tes  <- brm(formula = antagonistic ~ gower_log_sc + (1|TES),
                            data = trait_dist, family = "bernoulli", cores = 2,
                            silent = 2, refresh = 0)
## absolute distance

ant_a  <- brm(formula = antagonistic ~ dist_hmax_a_sc + 
                dist_seedmass_a_sc + dist_sla_a_sc,
              data = trait_dist, family = "bernoulli", cores = 2,
              silent = 2, refresh = 0)

ant_a_ias  <- brm(formula = antagonistic ~ dist_hmax_a_sc + 
                      dist_seedmass_a_sc + 
                      dist_sla_a_sc + (1|IAS),
                    data = trait_dist, family = "bernoulli", cores = 2,
                    silent = 2, refresh = 0)

ant_a_tes  <- brm(formula = antagonistic ~ dist_hmax_a_sc + 
                          dist_seedmass_a_sc + 
                          dist_sla_a_sc + (1|TES),
                        data = trait_dist, family = "bernoulli", cores = 2,
                        silent = 2, refresh = 0)
## hierarchical distance

ant_h  <- brm(formula = antagonistic ~ dist_hmax_h_sc + 
                dist_seedmass_h_sc + dist_sla_h_sc,
              data = trait_dist, family = "bernoulli", cores = 2,
              silent = 2, refresh = 0)

ant_h_ias  <- brm(formula = antagonistic ~ dist_hmax_h_sc + 
                      dist_seedmass_h_sc + 
                      dist_sla_h_sc + (1|IAS),
                    data = trait_dist, family = "bernoulli", cores = 2,
                    silent = 2, refresh = 0)

ant_h_tes  <- brm(formula = antagonistic ~ dist_hmax_h_sc + 
                          dist_seedmass_h_sc + 
                          dist_sla_h_sc + (1|TES),
                        data = trait_dist, family = "bernoulli", cores = 2,
                        silent = 2, refresh = 0)
## save models

save(ant_gower, ant_gower_ias, ant_gower_tes,
     ant_a, ant_a_ias, ant_a_tes, 
     ant_h, ant_h_ias, ant_h_tes, 
     file = "outputs/models/models_antago_traits.RData")

## extract results ####

vecmod <- c("ant_gower", "ant_gower_ias", "ant_gower_tes",
            "ant_a", "ant_a_ias", "ant_a_tes", 
            "ant_h", "ant_h_ias", "ant_h_tes")

listmod <- list(ant_gower, ant_gower_ias, ant_gower_tes,
                ant_a, ant_a_ias, ant_a_tes, 
                ant_h, ant_h_ias, ant_h_tes)

antfixef <- data.frame(mod = NA,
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
    antfixef <- rbind(antfixef, tmp)
    
  }
  
}

antfixef <- antfixef[2:nrow(antfixef),]

antfixef$mod <- factor(antfixef$mod, levels = c("ant_gower", "ant_gower_ias", "ant_gower_tes",
                                              "ant_a", "ant_a_ias", "ant_a_tes", 
                                              "ant_h", "ant_h_ias", "ant_h_tes"))

antfixef[antfixef$mod %in% c("ant_gower", "ant_a", "ant_h"), "type_random"] <- "No random"

antfixef[antfixef$mod %in% c("ant_gower_ias", "ant_a_ias", 
                           "ant_h_ias"), "type_random"] <- "IAS as random"
antfixef[antfixef$mod %in% c("ant_gower_tes", "ant_a_tes", 
                           "ant_h_tes"), "type_random"] <- "TES as random"


antfixef[antfixef$type_dist == "gower", "type_dist"] <- "Gower"
antfixef[antfixef$type_dist == "h", "type_dist"] <- "Hierarchical distance"
antfixef[antfixef$type_dist == "a", "type_dist"] <- "Absolute distance"

antfixef$type_dist <- factor(x = antfixef$type_dist, levels = c("Gower", "Absolute distance", "Hierarchical distance"))

antfixef[antfixef$variable %in% c("gower_log_sc"), "trait"] <- "Gower"
antfixef[antfixef$variable %in% c("dist_hmax_a_sc", "dist_hmax_h_sc"), "trait"] <- "Hmax"
antfixef[antfixef$variable %in% c("dist_seedmass_a_sc", "dist_seedmass_h_sc"), "trait"] <- "seedmass"
antfixef[antfixef$variable %in% c("dist_sla_a_sc", "dist_sla_h_sc"), "trait"] <- "sla"

write.csv(antfixef, "outputs/outputs_models_antago_traits.csv", row.names = F)
