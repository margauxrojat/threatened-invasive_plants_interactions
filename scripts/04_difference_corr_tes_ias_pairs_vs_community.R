# Evaluate difference of residual species correlations between TES-IAS pairs and the whole community ####

## load data ####
rescor_all <- read.csv("outputs/outputs_JSDMs_res_env_cor_all_pairs.csv")
rescor_ias_tes <- read.csv("outputs/outputs_JSDMs_res_env_cor_TES_IAS_pairs.csv")

## random sampling in the whole community ####
vecmean_all <- vector(mode = "numeric")

for (i in 1:10000){
  tmp <- mean(sample(rescor_all$res_cor, 100))
  
  vecmean_all <- c(vecmean_all, tmp)
  i = i+1
}

vecmean_all <- as.data.frame(vecmean_all)


## random sampling in TES-IAS pairs correlations ####

vecmean_iastes <- vector(mode = "numeric")

for (i in 1:10000){
  tmp <- mean(sample(rescor_ias_tes$res_cor, 100))
  
  vecmean_iastes <- c(vecmean_iastes, tmp)
  i = i+1
}

vecmean_iastes <- as.data.frame(vecmean_iastes)

results4ridges <- rbind(cbind(data.frame(values = vecmean_all$vecmean_all, name = "All pairs")),
                        cbind(data.frame(values = vecmean_iastes$vecmean_iastes, name = "TES-IAS pairs")))
write.csv(results4ridges, "outputs/outputs_difference_corr_tes_ias_pairs_vs_community.csv", row.names = F)
