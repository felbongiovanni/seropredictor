library(seropredictor)
install_packages()
set.seed(123)

# Important arguments for reading in job index from slurm job array (for parallelisation)
args <- commandArgs(trailingOnly = TRUE)
idx <- as.numeric(args[1])

# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
load(here("est_TSI_longitudinal/simulated_data/data/longitudinal_data.rds"))
colnames(longitudinal_data)[4:ncol(longitudinal_data)] <- c("protein_1", "protein_2", "protein_3", "protein_4", "protein_5")
# Load cross-sectional data
load(here("est_TSI_longitudinal/simulated_data/data/limited_long_data.rds"))
colnames(limited_long_data)[3:ncol(limited_long_data)] <- c("protein_1", "protein_2", "protein_3", "protein_4", "protein_5")

# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_longitudinal_data(longitudinal_data)
check_TSI_data(limited_long_data)

# Step 3) declare the specific antigens you would like to use to estimate TSI. Note that these must match exactly to the column names in the data frame.
no_antigens <- 5
combo_grid <- generate_combo_grid(colnames(limited_long_data)[3:ncol(limited_long_data)], no_antigens, limited_long_data)
combo_grid <- combo_grid %>%
  select(all_of(paste("antigen", 1:no_antigens, sep = "_")), ID) %>%
  distinct()
selected_antigens <- unlist(combo_grid[idx, 1:no_antigens])

# Step 4) specify the population-level prior mean and sd for LLPC half-life (d_l), level of pre-existing antibodies (A_0), and the increase of antibodies upon exposure (beta)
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
selected_id <- combo_grid$ID[idx]
stan_data <- prepare_stan_data_TSI(longitudinal_data, selected_antigens, no_antigens, chosen_priors, selected_id, NA, limited_long_data)

# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- parallelly::availableCores()-1
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

stan_fit <- rstan::stan(file = here(paste0("est_TSI_longitudinal/stan_scripts/gamma_likelihood/TSI_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 20000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 246,
                        init = list(list(delta = 100),
                                    list(delta = 150),
                                    list(delta = 200),
                                    list(delta = 300)))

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
file_name <- "posterior_predictives"

posterior_predictive_gamma(model_posteriors, stan_data, longitudinal_data, ids_to_plot, antigens_to_plot, save_path, file_name)

# Step 12) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("kinetics_modelling/simulated_data/results/", no_antigens, "_antigens_model_diagnostics.rds")))
save(model_posteriors, file = here(paste0("kinetics_modelling/simulated_data/results/", no_antigens, "_antigens_model_posteriors.rds")))














