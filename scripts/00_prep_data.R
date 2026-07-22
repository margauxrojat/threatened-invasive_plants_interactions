# prep data ####

## load raw forest plot data ####
data <- read.csv("raw_data/dataset_147_forest_plots.csv", sep = ";")

# keep only species that are present in at least 4 plots 

data$tmp <- 1
sp2keep <- aggregate(tmp~ tax_id, data = data, FUN = sum)[which(aggregate(tmp~ tax_id, data = data, FUN = sum)$tmp > 3),]$tax_id
data <- data[data$tax_id %in% sp2keep, 1:4]

write.csv(data, "data/dataset_147_plots_157_sp.csv", row.names = F)


## Trait data ####
trefl_lhs <- read.csv("raw_data/data_lhs_traits_ias_tes.csv")

# log_transform the trait values 
trefl_lhs$sla_log <- log(trefl_lhs$sla_mean)
trefl_lhs$seedmass_log <- log(trefl_lhs$seedmass_mean)
trefl_lhs$hmax_log <- log(trefl_lhs$h_max_mean)

# create table with TES IAS pairs
ias_tes <- expand.grid(trefl_lhs[trefl_lhs$biogeo_status == "IAS",]$tax_id, 
                    trefl_lhs[trefl_lhs$biogeo_status == "TES",]$tax_id)
names(ias_tes) <- c("IAS", "TES")

for (n in 1:nrow(ias_tes)){
  ias_tes$sla_IAS[n] <- trefl_lhs[trefl_lhs$tax_id == ias_tes$IAS[n], "sla_log"]
  ias_tes$sla_TES[n] <- trefl_lhs[trefl_lhs$tax_id == ias_tes$TES[n], "sla_log"]
  ias_tes$hmax_IAS[n] <- trefl_lhs[trefl_lhs$tax_id == ias_tes$IAS[n], "hmax_log"]
  ias_tes$hmax_TES[n] <- trefl_lhs[trefl_lhs$tax_id == ias_tes$TES[n], "hmax_log"]
  ias_tes$seedmass_IAS[n] <- trefl_lhs[trefl_lhs$tax_id == ias_tes$IAS[n], "seedmass_log"]
  ias_tes$seedmass_TES[n] <- trefl_lhs[trefl_lhs$tax_id == ias_tes$TES[n], "seedmass_log"]
  
}

#### calculate pairs trait distances####
##### hierarchical distance - trait hierarchy hypothesis ####
ias_tes$dist_sla_h <- ias_tes$sla_IAS - ias_tes$sla_TES
ias_tes$dist_seedmass_h <- ias_tes$seedmass_IAS - ias_tes$seedmass_TES
ias_tes$dist_hmax_h <- ias_tes$hmax_IAS - ias_tes$hmax_TES

##### absolute distance - trait similarity hypothesis ####
ias_tes$dist_sla_abs <- abs(ias_tes$sla_IAS - ias_tes$sla_TES)
ias_tes$dist_seedmass_abs <- abs(ias_tes$seedmass_IAS - ias_tes$seedmass_TES)
ias_tes$dist_hmax_abs <- abs(ias_tes$hmax_IAS - ias_tes$hmax_TES)

#### scale variables#####
ias_tes$dist_sla_h_sc <- as.numeric(scale(ias_tes$dist_sla_h))
ias_tes$dist_seedmass_h_sc <- as.numeric(scale(ias_tes$dist_seedmass_h))
ias_tes$dist_hmax_h_sc <- as.numeric(scale(ias_tes$dist_hmax_h))

ias_tes$dist_sla_a_sc <- as.numeric(scale(ias_tes$dist_sla_abs))
ias_tes$dist_seedmass_a_sc <- as.numeric(scale(ias_tes$dist_seedmass_abs))
ias_tes$dist_hmax_a_sc <- as.numeric(scale(ias_tes$dist_hmax_abs))

### Calculate Gower's distance ####
tab4dist <- trefl_lhs[, c("tax_id", "sla_log", "hmax_log", "seedmass_log")]
row.names(tab4dist) <- tab4dist$tax_id
tab4dist$tax_id <- NULL

daisy.mat <- as.matrix(cluster::daisy(tab4dist, metric="gower"))

for (n in 1:nrow(ias_tes)){
  
  ias_tes$gower[n] <- daisy.mat[row.names(daisy.mat) == ias_tes$IAS[n], 
                                colnames(daisy.mat) == ias_tes$TES[n]]
  
}

ias_tes$gower_log <- log(ias_tes$gower)
ias_tes$gower_log_sc <- scale(ias_tes$gower_log)[,1]

ias_tes$gower <- NULL
ias_tes$gower_log <- NULL
write.csv(ias_tes, "data/data_trait_distances_55_sp.csv", row.names= F)
