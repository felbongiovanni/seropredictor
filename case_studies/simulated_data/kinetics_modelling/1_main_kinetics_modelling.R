library(seropredictor)
install_packages()
set.seed(123)


# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
load(here("case_studies/simulated_data/data/longitudinal_data.rds"))
# Required for plotting later to test parameter value recovery
load(here("case_studies/simulated_data/data/pop_params.rds"))


# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed all checks.
check_longitudinal_data(longitudinal_data)


# Step 3) declare the specific antigens you would like to model the antibody response to. Note that these must match exactly to the column names in the data frame.
selected_antigens <- c("antigen_1", "antigen_2", "antigen_3", "antigen_4", "antigen_5")
no_antigens <- length(selected_antigens)


# Step 4) specify the population-level prior mean and sd for LLPC half-life (d_l), level of pre-existing antibodies (A_0), and the increase of antibodies upon exposure (beta)
chosen_priors <- setNames(vector("list", no_antigens*6),
                          c(paste0("A", seq_len(no_antigens), "_dl_mean"),
                            paste0("A", seq_len(no_antigens), "_A0_mean"),
                            paste0("A", seq_len(no_antigens), "_beta_mean"),
                            paste0("A", seq_len(no_antigens), "_dl_SD"),
                            paste0("A", seq_len(no_antigens), "_A0_SD"),
                            paste0("A", seq_len(no_antigens), "_beta_SD")))

chosen_priors$A1_dl_mean <- 150
chosen_priors$A2_dl_mean <- 150
chosen_priors$A3_dl_mean <- 150
chosen_priors$A4_dl_mean <- 150
chosen_priors$A5_dl_mean <- 150

chosen_priors$A1_dl_SD <- 0.35
chosen_priors$A2_dl_SD <- 0.35
chosen_priors$A3_dl_SD <- 0.35
chosen_priors$A4_dl_SD <- 0.35
chosen_priors$A5_dl_SD <- 0.35

chosen_priors$A1_A0_mean <- 2000
chosen_priors$A2_A0_mean <- 2000
chosen_priors$A3_A0_mean <- 2000
chosen_priors$A4_A0_mean <- 2000
chosen_priors$A5_A0_mean <- 2000

chosen_priors$A1_A0_SD <- 0.35
chosen_priors$A2_A0_SD <- 0.35
chosen_priors$A3_A0_SD <- 0.35
chosen_priors$A4_A0_SD <- 0.35
chosen_priors$A5_A0_SD <- 0.35

chosen_priors$A1_beta_mean <- 8000
chosen_priors$A2_beta_mean <- 8000
chosen_priors$A3_beta_mean <- 8000
chosen_priors$A4_beta_mean <- 8000
chosen_priors$A5_beta_mean <- 8000

chosen_priors$A1_beta_SD <- 0.25
chosen_priors$A2_beta_SD <- 0.25
chosen_priors$A3_beta_SD <- 0.25
chosen_priors$A4_beta_SD <- 0.25
chosen_priors$A5_beta_SD <- 0.25


# Step 5) prepare data in format appropriate for Stan.
stan_data <- prepare_stan_data(longitudinal_data, selected_antigens, no_antigens, chosen_priors)


# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- 4
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

stan_fit <- rstan::stan(file = here(paste0("stan_scripts/antibody_kinetics_modelling/gamma_likelihood/kinetics_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = FALSE,
                        seed = 123)


# Step 7) check key diagnostics of Stan fit.
model_diagnostics <- stan_diagnostics(stan_fit)


# Step 8) plot diagnostics for parameters of choice and check other diagnostics.
# the traceplot allows us to see whether all chains converged
traceplot(stan_fit, pars = c("A1_dl_mu", "A2_dl_mu", "A3_dl_mu", "A4_dl_mu", "A5_dl_mu", "rate"))
# the pairs plot allows us to see correlation between parameters
pairs(stan_fit, pars = c("A1_A0_mu", "A1_beta_mu", "A1_rho_mu", "A1_da_mu", "A1_ds_mu", "A1_dl_mu", "rate"))

# Note that while the two plotting arguments above are quite necessary for checking model diagnostics, the checks below are more extensive to identify deeper model issues (if they exist) and can be seen as optional if other model diagnostics such as Rhat and effective sample size are fine.
np <- nuts_params(stan_fit) # extract measures for further model investigation, such as step size and tree depth
lp <- log_posterior(stan_fit) # extracts log posterior quantities
mcmc_nuts_acceptance(np, lp) # plots the average acceptance probability and log posterior from the model fit
mcmc_nuts_divergence(np, lp) # plots the number of divergences from the model fit
mcmc_nuts_stepsize(np, lp) # plots the average step size used for each chain
mcmc_nuts_treedepth(np, lp) # plots the average tree depth used for the model fit


# Step 9) extract posteriors.
model_posteriors <- rstan::extract(stan_fit)


# Step 10) plot posterior samples for parameters of choice.
pop_means_plot(model_posteriors) # population-level means
pop_sd_plot(model_posteriors) # population-level SDs


# Step 11) plot posterior predictive
ids_to_plot <- sample(unique(longitudinal_data$ID), 3)
antigens_to_plot <- sample(selected_antigens, 2)
save_path <- here("case_studies/simulated_data/results/plots/")
file_name <- "posterior_predictives_sample"

posterior_predictive_gamma(model_posteriors, stan_data, longitudinal_data, ids_to_plot, antigens_to_plot, save_path, file_name)


# Step 12) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("case_studies/simulated_data/results/", no_antigens, "_antigens_model_diagnostics.rds")))
save(model_posteriors, file = here(paste0("case_studies/simulated_data/results/", no_antigens, "_antigens_model_posteriors.rds")))














