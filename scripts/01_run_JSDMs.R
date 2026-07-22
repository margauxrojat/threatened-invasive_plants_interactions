# RUN JSDMs####
library(jSDM)

# load abundance data  #####
data <- read.csv("data/dataset_147_plots_157_sp.csv")

# Transform data to avoid large values ####
data$count_log <- ceiling(log(data$count + 1))
range(data$count_log) # 1 à 8

# transform data in matrix ####
data <- as.data.frame(data)
mat <- fossil::create.matrix(x = data, 
                             tax.name = "plot_id", 
                             locality = "tax_id",
                             abund = T, 
                             abund.col = "count_log")

rm(data)
range(mat) # 0 8

save(mat, file = "data/matrix_abu_log_157_sp.RData")

# load environmental variables  ####
allvar_sc <- read.csv(file = "data/dataset_var_env_scaled_147_plots.csv")

# Run a model without LV ####

# formula
formula_allvar <- paste0("~ management_magn + management_freq + disturbance_binary +",
                         "mean_an_rainfall +",
                         "rain_season + elevation + PET_mean + twi")
burnin <- 10000
mcmc <- 10000
thin<- 10


mod_log_nolv <- jSDM::jSDM_poisson_log(
  # Chains
  burnin=burnin,
  mcmc=mcmc,
  thin=thin,
  # Response variable
  count_data=mat,
  # Explanatory variables
  site_formula=formula_allvar,
  site_data=allvar_sc,
  n_latent=0 ,
  site_effect="random",
  # Starting values
  beta_start=0,
  lambda_start=0,
  W_start=0,
  alpha_start=0,
  V_alpha=1,
  # Priors
  shape_Valpha=0.5,
  rate_Valpha=0.0005,
  mu_beta=0,
  V_beta=10,
  mu_lambda=0,
  V_lambda=10,
  # Various
  seed=1234,
  ropt=0.44,
  verbose=1)
save(mod_log_nolv, file="outputs/JSDMs/mod_log_nolv_v_lambda_10.RData")


# Calculate residuals ####

# --------------------------------
# Sorting species automatically
# using PCA on quantile residuals from DHARMa
# --------------------------------

# install.packages("DHARMa")
# library(DHARMa)

# Get X (contrast matrix with intercept)
mf.suit <- model.frame(formula=formula_allvar,
                       data=as.data.frame(allvar_sc),
                       na.action=na.pass)
X <- model.matrix(attr(mf.suit, "terms"), data=mf.suit)

# Simulate data for each observation
# from model with no latent variables.
n_sim <- mcmc / thin
sim_data <- matrix(NA, nrow=n_sites * n_species, ncol=n_sim)
lambda_sim <- array(NA, dim=c(n_sites, n_species, n_sim))
# Prepare beta_sim
n_q <- nrow(mod_log_nolv$model_spec$beta_start)
beta_sim <- array(NA, dim=c(n_q, n_species, n_sim))
for (j in 1:n_species) {
  # Transpose mcmc to get dimensions c(n_q, n_sim)
  beta_sim[, j, ] <- t(mod_log_nolv$mcmc.sp[[j]])
}

# Set seed and simulate observations
seed <- 1234
set.seed(seed)
for (s in 1:n_sim) {
  alpha_sim <- mod_log_nolv$mcmc.alpha[s, ]
  Z_sim <- alpha_sim + X %*% beta_sim[, , s]
  # Presence-absence matrix Y
  Y_sim <- matrix(rpois(n=1, lambda=exp(c(Z_sim))), nrow=n_sites)
  sim_data[, s] <- c(Y_sim)
}

# Get residuals using package DHARMa
Y <- mat
qres <- DHARMa::getQuantile(
  simulations=sim_data,
  observed=c(as.matrix(Y)),
  integerResponse=TRUE,
  method="PIT")

# Scaled residuals as matrix nsites * nspecies
qresiduals <- matrix(qres, nrow=n_sites)

# ACP on residuals
pca <- prcomp(qresiduals,  scale=FALSE)
sp_max_PC1 <- which.max(abs(pca$rotation[, "PC1"])) # 141
sp_max_PC2 <- which.max(abs(pca$rotation[, "PC2"])) # 117
sp_max <- c(sp_max_PC1, sp_max_PC2)

# Reordering species
mat_ord <- mat
mat_ord[, c(1, 2)] <- mat[, c(sp_max_PC1, sp_max_PC2)]
mat_ord[, c(sp_max_PC1, sp_max_PC2)] <- mat[, c(1, 2)]

colnames(mat_ord)[c(1, 2)] <- colnames(mat)[c(sp_max_PC1, sp_max_PC2)]
colnames(mat_ord)[c(sp_max_PC1, sp_max_PC2)] <- colnames(mat)[c(1, 2)]

save(mat_ord, file = "data/matrix_ord_abu_log_157_sp.RData")

# --------------------------------
# mod_log_lv: two latent variables ####
# --------------------------------

beta_start_lv <- as.numeric(unlist(lapply(mod_log_nolv$mcmc.sp, function(x) {apply(x, 2, mean)})))
beta_start_lv <- matrix(beta_start_lv, ncol=n_species)
n_latent_lv <- 2
V_lambda_lv <- 10

mod_log_lv_v_lambda_10 <- jSDM::jSDM_poisson_log(
  # Chains
  burnin=10000,
  mcmc=10000,
  thin=10,
  # Response variable
  count_data=mat_ord, # ! mat with ordered species
  # Explanatory variables
  site_formula=formula_allvar,
  site_data=allvar_sc,
  n_latent=2 ,
  site_effect="random",
  # Starting values
  beta_start=beta_start_lv,
  lambda_start=0,
  W_start=0,
  alpha_start=0,
  V_alpha=1,
  # Priors
  shape_Valpha=0.5,
  rate_Valpha=0.0005,
  mu_beta=0,
  V_beta=10,
  mu_lambda=0,
  V_lambda=10,
  # Various
  seed=1234,
  ropt=0.44,
  verbose=1)
save(mod_log_lv_v_lambda_10, file="outputs/JSDMs/mod_log_ord_lv_v_lambda_10.RData")
