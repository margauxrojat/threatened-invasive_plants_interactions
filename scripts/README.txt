00_prep_data.R
Objective: prepare raw data for analyses.
(i) load forest plot data and remove rare species (present in =< 3 plots)
(ii) load trait data and measure several functional distinctiveness indices between threatened endemic species and invasive alien species 

01_run_JSDMs.R
Objective: run JSDM M3
(i) load and transform abundance data and environmental variables
(ii) run and save JSDM M3

02_JSDMs_deviance.R
Objective: fit several JSDMs of increasing complexity and quantify the relative contribution of biotic and abiotic variables to the variability in species abundance classes across sites

03_extract_res_corr_env_corr_values_jsdms.R
Objective: Load JSDM M3 and extract both environmental and residual species correlation matrices

04_difference_corr_tes_ias_pairs_vs_community.R
Objective: test hypothesis H1, determine whether TES-IAS pairs exhibited more negative species correlations than average

05_analyses_antago_jsdms.R
Objective: test hypothesis H2, determine whether species in TES-IAS pairs described as antagonistic by experts are negatively associated in JSDMs

06_analyses_jsdms_traits.R
Objective: test hypothesis H3, determine whether species in TES-IAS pairs negatively associated in JSDMs are functionally similar

07_analyses_antago_traits.R
Objective: test hypothesis H4, determine whether species in TES-IAS pairs described as antagonistic by experts are functionally similar

08_variance_analysis_mods.R 
Objective: Calculate the coefficients of determination R² of the fitted relationships from analyses 05 to 07 with the bayes_R2() function

09_figures.R
Objective: load data and make figures 3 to 5