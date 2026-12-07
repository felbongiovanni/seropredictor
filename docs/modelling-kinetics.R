## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----setup, include = FALSE---------------------------------------------------
devtools::document()
library(seropredictor)
install_packages()

## ----include = FALSE----------------------------------------------------------
load(here("case_studies/simulated_data/data/longitudinal_data.rds"))

## -----------------------------------------------------------------------------
head(longitudinal_data, n = 20)

## -----------------------------------------------------------------------------
selected_antigens <- c("antigen_2", "antigen_5")

## -----------------------------------------------------------------------------
no_antigens <- length(selected_antigens)

## -----------------------------------------------------------------------------
# Initialise empty list for population-level parameters for the number of
# antigens specified for modelling
chosen_priors <- setNames(vector("list", no_antigens*6),
                          c(paste0("A", seq_len(no_antigens), "_dl_mean"),
                            paste0("A", seq_len(no_antigens), "_A0_mean"),
                            paste0("A", seq_len(no_antigens), "_beta_mean"),
                            paste0("A", seq_len(no_antigens), "_dl_SD"),
                            paste0("A", seq_len(no_antigens), "_A0_SD"),
                            paste0("A", seq_len(no_antigens), "_beta_SD")))

# Choose prior values. Note that choice of SD should be on log-scale, given it
# will be the logarithm of scale of the lognormal distribution. The specified
# means will be transformed to the logarithm of location within Stan.
chosen_priors$A1_dl_mean <- 150
chosen_priors$A2_dl_mean <- 150

chosen_priors$A1_dl_SD <- 0.35
chosen_priors$A2_dl_SD <- 0.35

chosen_priors$A1_A0_mean <- 2000
chosen_priors$A2_A0_mean <- 2000

chosen_priors$A1_A0_SD <- 0.35
chosen_priors$A2_A0_SD <- 0.35

chosen_priors$A1_beta_mean <- 8000
chosen_priors$A2_beta_mean <- 8000

chosen_priors$A1_beta_SD <- 0.25
chosen_priors$A2_beta_SD <- 0.25


## -----------------------------------------------------------------------------
stan_data <- prepare_stan_data(longitudinal_data, selected_antigens, no_antigens, chosen_priors)
head(stan_data)

## -----------------------------------------------------------------------------
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_chains <- 4
n_cores <- n_chains
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

## ----eval = FALSE-------------------------------------------------------------
# stan_fit <- rstan::stan(file = here(paste0("stan_scripts/antibody_kinetics_modelling/gamma_likelihood/kinetics_modelling_", no_antigens, "_antigens.stan")),
#                         data = stan_data,
#                         iter = 30000,
#                         warmup = 10000,
#                         control = control_params,
#                         chains = n_chains,
#                         save_warmup = FALSE,
#                         seed = 123)

## ----include = FALSE----------------------------------------------------------
load(here("case_studies/simulated_data/results/antigen_2_antigen_5_model_fit.rds"))

## -----------------------------------------------------------------------------
model_diagnostics <- stan_diagnostics(stan_fit)

## -----------------------------------------------------------------------------
model_diagnostics$comp_time

## -----------------------------------------------------------------------------
head(model_diagnostics$summary_stats)

## ----fig.width=10, fig.height=7, out.width="90%", dpi = 300-------------------
traceplot(stan_fit, pars = c("A1_dl_mu", "A2_dl_mu", "rate"))

## ----fig.width=12, fig.height=9, out.width="90%", warning=FALSE, dpi = 300----
pairs(stan_fit, pars = c("A1_A0_mu", "A1_beta_mu", "A1_rho_mu", "A1_da_mu", "A1_ds_mu", "A1_dl_mu", "rate"))

## -----------------------------------------------------------------------------
model_posteriors <- rstan::extract(stan_fit)

dim(model_posteriors$A1_A0_mu) # dimensions for a population-level parameter.
## This will be equal to the number of sampling iterations x the number of
# chains


dim(model_posteriors$A1_A_0) # dimensions for an individual-level parameter.
# This will be equal to (the number of sampling iterations x the number of
# chains) x the number of individuals in the longitudinal cohort

## -----------------------------------------------------------------------------
head(summary(stan_fit)$summary)

## ----message = FALSE----------------------------------------------------------
plot_params <- c("A1_dl_mu", "A2_dl_mu") # these must be written exactly as they are written in the Stan file
save_path <- here("case_studies/simulated_data/results/plots/")
file_name <- "marginal_dist_pop_dl"
marginal_distributions(model_posteriors, 
                       plot_params, 
                       selected_antigens, 
                       save_path, 
                       file_name)

## ----echo = FALSE, fig.width=12, fig.height=9, out.width="90%", dpi = 300-----
knitr::include_graphics(paste0(save_path, file_name, ".png"))

## -----------------------------------------------------------------------------
mean(model_posteriors$A1_dl_mu) # posterior mean
median(model_posteriors$A1_dl_mu) # posterior median
bayestestR::ci(model_posteriors$A1_dl_mu, 0.95) # 95% credible interval

## ----message = FALSE, fig.width=10, fig.height=5, out.width="90%", dpi = 300----
set.seed(42)
ids_to_plot <- sample(unique(longitudinal_data$ID), 3)
antigens_to_plot <- selected_antigens
save_path <- here("case_studies/simulated_data/results/plots/")
file_name <- "posterior_predictives_sample"

posterior_predictive_gamma(model_posteriors, 
                           stan_data, 
                           longitudinal_data, 
                           ids_to_plot, 
                           antigens_to_plot, 
                           save_path, 
                           file_name)

