# Variance analysis models ####
library(brms)

## models from analyses antago ~ JSDMs / Fig. 4 ####
load("outputs/models/models_antago_jsdms.RData")
ls()

# Variance explained by residual correlations both positive and negative [-1;1]
R2_all <- bayes_R2(antago_jsdms_all)[,1]
round(R2_all*100, digits = 1) # 0.8%

# Variance explained by negative residual correlations [-1;0]
R2_neg <- bayes_R2(antago_jsdms_neg)[,1]
round(R2_neg*100, digits = 1) # 0.23%

# Variance explained by positive residual correlations [0;1]
R2_pos <- bayes_R2(antago_jsdms_pos)[,1]
round(R2_pos*100, digits = 1) # 0.53%

## models from analyses JSDMs ~ traits / Fig. 5 ####

# what part of species correlations derived from JSDMs are explained by trait distances (fixed effects)
# and what part by the identity of IAS and TES 

### A. JSDM residual correlations ####
load("outputs/models/models_jsdms_traits.RData")
ls()

#### 1. Gower's distance
# Part explained by fixed effects
R2_fixed <- round(bayes_R2(mod_gower, re_formula = NA)[,1] *100, digits = 1)
# Part explained by fixed effects and IAS identity as random effects
R2_random_ias <- round(bayes_R2(mod_gower_ias)[,1]*100, digits = 1) 
# Part explained by fixed effects and TES identity as random effects
R2_random_tes <- round(bayes_R2(mod_gower_tes)[,1]*100, digits = 1) 

#### 2. Functional difference
# Part explained by fixed effects
R2_fixed <- round(bayes_R2(mod_a, re_formula = NA)[,1]*100, digits = 1)
# Part explained by fixed effects and IAS identity as random effects
R2_random_ias <- round(bayes_R2(mod_a_ias)[,1]*100, digits = 1) 
# Part explained by fixed effects and TES identity as random effects
R2_random_tes <- round(bayes_R2(mod_a_tes)[,1]*100, digits = 1) 

#### 3. Functional hierarchy
# Part explained by fixed effects
R2_fixed <- round(bayes_R2(mod_h, re_formula = NA)[,1]*100, digits = 1)
# Part explained by fixed effects and IAS identity as random effects
R2_random_ias <- round(bayes_R2(mod_h_ias)[,1]*100, digits = 1) 
# Part explained by fixed effects and TES identity as random effects
R2_random_tes <- round(bayes_R2(mod_h_tes)[,1]*100, digits = 1) 

### B. Expert-based antagonism status ####
load("outputs/models/models_antago_traits.RData")
ls()

#### 1. Gower's distance
# Part explained by fixed effects
R2_fixed <- round(bayes_R2(ant_gower, re_formula = NA)[,1] *100, digits = 1)
# Part explained by fixed effects and IAS identity as random effects
R2_random_ias <- round(bayes_R2(ant_gower_ias)[,1]*100, digits = 1)
# Part explained by fixed effects and TES identity as random effects
R2_random_tes <- round(bayes_R2(ant_gower_tes)[,1]*100, digits = 1) 


#### 2. Functional difference
# Part explained by fixed effects
R2_fixed <- round(bayes_R2(ant_a, re_formula = NA)[,1]*100, digits = 1)
# Part explained by fixed effects and IAS identity as random effects
R2_random_ias <- round(bayes_R2(ant_a_ias)[,1] *100, digits = 1) 
# Part explained by fixed effects and TES identity as random effects
R2_random_tes <- round(bayes_R2(ant_a_tes)[,1] *100, digits = 1) 

#### 3. Functional hierarchy
# Part explained by fixed effects
R2_fixed <- round(bayes_R2(ant_h, re_formula = NA)[,1]*100, digits = 1)
# Part explained by fixed effects and IAS identity as random effects
R2_random_ias <- round(bayes_R2(ant_h_ias)[,1] *100, digits = 1)
# Part explained by fixed effects and TES identity as random effects
R2_random_tes <- round(bayes_R2(ant_h_tes)[,1]*100, digits = 1) 

