source(here::here("functions/setup.R"))
source(here::here("functions/checks.R"))
source(here::here("functions/stats_functions.R"))
source(here::here("functions/stan_setup.R"))
source(here::here("functions/stan_output.R"))
source(here::here("functions/stan_output_sim_data.R"))
# replace with:
# library(seropredictor)
# install_packages()

set.seed(123)

# Required for plotting later
load(here("kinetics_modelling/simulated_data/data/pop_params.rds"))

# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
load(here("kinetics_modelling/simulated_data/data/longitudinal_data.rds"))

# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_data(longitudinal_data)

# Step 3) declare the specific antigens you would like to model the antibody response to. Note that these must match exactly to the column names in the data frame.
selected_antigens <- c("antigen_1", "antigen_2", "antigen_3", "antigen_4", "antigen_5")
no_antigens <- length(selected_antigens)

# Step 4) specify the population-level prior mean and sd for LLPC half-life (dl), level of pre-existing antibodies (A0), and the increase of antibodies upon exposure (beta)
chosen_priors <- setNames(vector("list", no_antigens*6),
                          c(paste0("A", seq_len(no_antigens), "_dl_mean"),
                            paste0("A", seq_len(no_antigens), "_A0_mean"),
                            paste0("A", seq_len(no_antigens), "_beta_mean"),
                            paste0("A", seq_len(no_antigens), "_dl_SD"),
                            paste0("A", seq_len(no_antigens), "_A0_SD"),
                            paste0("A", seq_len(no_antigens), "_beta_SD")))

chosen_priors$A1_dl_mean <- chosen_priors$A2_dl_mean <- chosen_priors$A3_dl_mean <- chosen_priors$A4_dl_mean <- chosen_priors$A5_dl_mean <- 250

chosen_priors$A1_dl_SD <- chosen_priors$A2_dl_SD <- chosen_priors$A3_dl_SD <- chosen_priors$A4_dl_SD <- chosen_priors$A5_dl_SD <- 0.4

chosen_priors$A1_A0_mean <- chosen_priors$A2_A0_mean <- chosen_priors$A3_A0_mean <- chosen_priors$A4_A0_mean <- chosen_priors$A5_A0_mean <- 3000

chosen_priors$A1_A0_SD <- chosen_priors$A2_A0_SD <- chosen_priors$A3_A0_SD <- chosen_priors$A4_A0_SD <- chosen_priors$A5_A0_SD <- 0.4

chosen_priors$A1_beta_mean <- chosen_priors$A2_beta_mean <- chosen_priors$A3_beta_mean <- chosen_priors$A4_beta_mean <- chosen_priors$A5_beta_mean <- 4500

chosen_priors$A1_beta_SD <- chosen_priors$A2_beta_SD <- chosen_priors$A3_beta_SD <- chosen_priors$A4_beta_SD <- chosen_priors$A5_beta_SD <- 0.3

# Step 5) prepare data in format appropriate for Stan.
stan_data <- prepare_stan_data(longitudinal_data, selected_antigens, no_antigens, chosen_priors)

# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- parallelly::availableCores()-1
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

stan_fit <- rstan::stan(file = here(paste0("kinetics_modelling/stan_scripts/kinetics_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 20000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE)

# Step 7) check key diagnostics of Stan fit.
model_diagnostics <- stan_diagnostics(stan_fit)

# Step 8) plot diagnostics for parameters of choice and check other diagnostics.
traceplot(stan_fit, pars = c("A1_dl_mu", "A2_dl_mu", "A3_dl_mu", "A4_dl_mu", "A5_dl_mu", "rate"))
pairs(stan_fit, pars = c("A1_A0_mu", "A1_beta_mu", "A1_rho_mu", "A1_da_mu", "A1_ds_mu", "A1_dl_mu", "rate"))

np <- nuts_params(stan_fit)
lp <- log_posterior(stan_fit)
mcmc_nuts_acceptance(np, lp)
mcmc_nuts_divergence(np, lp)
mcmc_nuts_stepsize(np, lp)
mcmc_nuts_treedepth(np, lp)
mcmc_nuts_energy(np)

# Step 9) extract posteriors.
model_posteriors <- rstan::extract(stan_fit)

# Step 10) plot posterior samples for parameters of choice.
pop_means_plot(model_posteriors)
pop_sd_plot(model_posteriors)

# Step 11) plot posterior predictive
ids_to_plot <- sample(unique(longitudinal_data$ID), 3)
antigens_to_plot <- sample(selected_antigens, 2)
save_path <- here("kinetics_modelling/simulated_data/results/plots/")

posterior_predictive(model_posteriors, stan_data, longitudinal_data, ids_to_plot, antigens_to_plot, save_path)

# Step 12) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("kinetics_modelling/simulated_data/results/", no_antigens, "_antigens_model_diagnostics.rds")))
save(model_posteriors, file = here(paste0("kinetics_modelling/simulated_data/results/", no_antigens, "_antigens_model_posteriors.rds")))














