# ====================
# Deviance
# ====================

# final model ran and converged properly
# I'm running additional models to determine the contribution of the environment,
# the site effect, etc., to the total variance in the distribution of my species across sites

# load data

# Abundances
load("data/matrix_ord_abu_log_157_sp.RData")

# Site characteristics
site_env <- read.csv("data/dataset_var_env_scaled_147_plots.csv")

# ====================
# Models
# ====================

out_dir <- "outputs/JSDMs"

# formula
formula <- paste0("~ management_magn + management_freq + disturbance_binary +",
                  "mean_an_rainfall +",
                  "rain_season + elevation + PET_mean + twi")

# site random effect + species intercept
mod_1 <- jSDM::jSDM_poisson_log(
  # Chains
  burnin=10000,
  mcmc=10000,
  thin=10,
  # Response variable
  count_data=mat_ord,
  # Explanatory variables
  site_formula=~1,
  site_data=site_env,
  n_latent=0,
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
save(mod_1, file=file.path(out_dir, "mod_1.RData"))

# site random effect + species intercept + species * env
mod_2 <- jSDM::jSDM_poisson_log(
  # Chains
  burnin=10000,
  mcmc=10000,
  thin=10,
  # Response variable
  count_data=mat_ord,
  # Explanatory variables
  site_formula=formula,
  site_data=site_env,
  n_latent=0,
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
save(mod_2, file=file.path(out_dir, "mod_2.RData"))

# site random effect + species intercept + species * env + species * latent
# > modèle fait dans le script 00_jsdms_final_log.R


## Calculate deviance ####

# Load models
for (i in 1:2) {
  if (! paste0("mod_", i) %in% ls()) {
    load(file.path(out_dir, paste0("mod_", i, ".RData")))
  }
}

# load le modèle full
load(file.path(out_dir, "260321_mod_log_ord_lv_v_lambda_10.RData"))

# Deviance of saturated model
logL_saturated <- sum(dpois(c(mat_log_ord), c(mat_log_ord), log=TRUE))
# Our function provides the same value
# logL_saturated <- log_likelihood_poisson(mat_log_ord, mat_log_ord)
deviance_saturated <- -2 * logL_saturated
# The NULL model provides an equivalent deviance value
# deviance_null <- mean(mod_null$mcmc.Deviance)
logL_null <- sum(dpois(c(mat_log_ord), mean(mat_log_ord), log=TRUE))
deviance_null <- -2 * logL_null
deviance_1 <- mean(mod_1$mcmc.Deviance) # site random effect + species intercept
deviance_2 <- mean(mod_2$mcmc.Deviance) # site random effect + species intercept + species * env
deviance_3 <- mean(mod_log_lv_v_lambda_10$mcmc.Deviance) # site random effect + species intercept + species * env + species * latent

# Percentage of deviance explained
pdev_1 <- round(100 * (deviance_null - deviance_1) / (deviance_null - deviance_saturated))
pdev_2 <- round(100 * (deviance_null - deviance_2) / (deviance_null - deviance_saturated))
pdev_3 <- round(100 * (deviance_null - deviance_3) / (deviance_null - deviance_saturated))

# Result table
mod <- c("null", "site + sp", "site + sp + sp*env", "site + sp + sp*env + sp*lat", "saturated") 
df <- data.frame(
  model=mod,
  deviance=round(c(deviance_null, deviance_1, deviance_2, deviance_3, deviance_saturated)),
  pdev=c(0, pdev_1, pdev_2, pdev_3, 100),
  add_dev=c(NA, pdev_1, pdev_2 - pdev_1, pdev_3 - pdev_2, 100 - pdev_3)
)
write.csv(df, file=file.path(out_dir, "deviance-partitioning_final.csv"), row.names=FALSE)

# End of file
