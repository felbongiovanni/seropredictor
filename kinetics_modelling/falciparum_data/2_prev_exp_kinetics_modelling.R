library(seropredictor)
install_packages()
set.seed(123)

# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
load(here("kinetics_modelling/falciparum_data/data/prev_exp_longitudinal.rds"))
longitudinal_data <- prev_exp
# Needed for priors
load(here("kinetics_modelling/falciparum_data/data/neg_controls.rds"))

# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_longitudinal_data(longitudinal_data)

# Step 3) declare the specific antigens you would like to model the antibody response to. Note that these must match exactly to the column names in the data frame.
selected_antigens <- c("GAMA",
                       "PTEX150",
                       "MSP8",
                       "PF3D7_1136200",
                       "PF3D7_0206200",
                       "MSP10",
                       "PFSEA1",
                       "PF10_0166",
                       "MSRP4",
                       "ASP",
                       "MSP1_19",
                       "EBA175",
                       "AMA1")
no_antigens <- length(selected_antigens)

# Step 4) specify the population-level prior mean and sd for LLPC half-life (d_l), level of pre-existing antibodies (A_0), and the increase of antibodies upon exposure (beta)
chosen_priors <- setNames(vector("list", no_antigens*6),
                          c(paste0("A", seq_len(no_antigens), "_dl_mean"),
                            paste0("A", seq_len(no_antigens), "_A0_mean"),
                            paste0("A", seq_len(no_antigens), "_beta_mean"),
                            paste0("A", seq_len(no_antigens), "_dl_SD"),
                            paste0("A", seq_len(no_antigens), "_A0_SD"),
                            paste0("A", seq_len(no_antigens), "_beta_SD")))

chosen_priors$A1_dl_mean <- chosen_priors$A2_dl_mean <- chosen_priors$A3_dl_mean <- chosen_priors$A4_dl_mean <- chosen_priors$A5_dl_mean <- chosen_priors$A6_dl_mean <- chosen_priors$A7_dl_mean <- chosen_priors$A8_dl_mean <- chosen_priors$A9_dl_mean <- chosen_priors$A10_dl_mean <- chosen_priors$A11_dl_mean <- chosen_priors$A12_dl_mean <- chosen_priors$A13_dl_mean <- 300

chosen_priors$A1_dl_SD <- chosen_priors$A2_dl_SD <- chosen_priors$A3_dl_SD <- chosen_priors$A4_dl_SD <- chosen_priors$A5_dl_SD <- chosen_priors$A6_dl_SD <- chosen_priors$A7_dl_SD <- chosen_priors$A8_dl_SD <- chosen_priors$A9_dl_SD <- chosen_priors$A10_dl_SD <- chosen_priors$A11_dl_SD <- chosen_priors$A12_dl_SD <- chosen_priors$A13_dl_SD <- 0.5

chosen_priors$A1_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[1]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A2_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[2]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A3_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[3]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A4_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[4]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A5_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[5]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A6_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[6]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A7_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[7]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A8_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[8]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A9_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[9]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A10_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[10]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A11_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[11]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A12_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[12]) %>%
  pull(MFI) %>%
  mean()
chosen_priors$A13_A0_mean <- neg_controls %>%
  filter(antigen == selected_antigens[13]) %>%
  pull(MFI) %>%
  mean()

chosen_priors$A1_A0_SD <- chosen_priors$A2_A0_SD <- chosen_priors$A3_A0_SD <- chosen_priors$A4_A0_SD <- chosen_priors$A5_A0_SD <- chosen_priors$A6_A0_SD <- chosen_priors$A7_A0_SD <- chosen_priors$A8_A0_SD <- chosen_priors$A9_A0_SD <- chosen_priors$A10_A0_SD <- chosen_priors$A11_A0_SD <- chosen_priors$A12_A0_SD <- chosen_priors$A13_A0_SD <- 0.5

chosen_priors$A1_beta_mean <- chosen_priors$A2_beta_mean <- chosen_priors$A3_beta_mean <- chosen_priors$A4_beta_mean <- chosen_priors$A5_beta_mean <- chosen_priors$A6_beta_mean <- chosen_priors$A7_beta_mean <- chosen_priors$A8_beta_mean <- chosen_priors$A9_beta_mean <- chosen_priors$A10_beta_mean <- chosen_priors$A11_beta_mean <- chosen_priors$A12_beta_mean <- chosen_priors$A13_beta_mean <- 9000

chosen_priors$A1_beta_SD <- chosen_priors$A2_beta_SD <- chosen_priors$A3_beta_SD <- chosen_priors$A4_beta_SD <- chosen_priors$A5_beta_SD <- chosen_priors$A6_beta_SD <- chosen_priors$A7_beta_SD <- chosen_priors$A8_beta_SD <- chosen_priors$A9_beta_SD <- chosen_priors$A10_beta_SD <- chosen_priors$A11_beta_SD <- chosen_priors$A12_beta_SD <- chosen_priors$A13_beta_SD <- 0.4

# Step 5) prepare data in format appropriate for Stan.
stan_data <- prepare_stan_data(longitudinal_data, selected_antigens, no_antigens, chosen_priors)

# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- parallelly::availableCores()-1
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

stan_fit <- rstan::stan(file = here(paste0("kinetics_modelling/stan_scripts/lognormal_likelihood/kinetics_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 246)

# Step 7) check key diagnostics of Stan fit.
model_diagnostics <- stan_diagnostics(stan_fit)

# Step 8) plot diagnostics for parameters of choice and check other diagnostics.
traceplot(stan_fit, pars = c("A1_dl_mu", "A13_dl_mu"))
pairs(stan_fit, pars = c("A1_beta_mu", "A1_rho_mu", "A1_ds_mu"))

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
plot_params <- c("A1_beta_mu", "A1_A0_mu")
save_path <- here("kinetics_modelling/falciparum_data/results/plots/")
file_name <- "A1_pop_params_posteriors"
marginal_distributions(model_posteriors, plot_params, selected_antigens, save_path, file_name)

# Step 11) plot posterior predictive
ids_to_plot <- sample(unique(longitudinal_data$ID), 4)
antigens_to_plot <- "PTEX150"
save_path <- here("kinetics_modelling/falciparum_data/results/plots/")
file_name <- "prev_exp_posterior_predictives_PTEX150"

posterior_predictive_lognormal(model_posteriors, stan_data, longitudinal_data, ids_to_plot, antigens_to_plot, save_path, file_name)

# Step 12) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("kinetics_modelling/falciparum_data/results/", no_antigens, "_antigens_prev_exp_lognormal_model_diagnostics.rds")))
save(model_posteriors, file = here(paste0("kinetics_modelling/falciparum_data/results/", no_antigens, "_antigens_prev_exp_lognormal_model_posteriors.rds")))







