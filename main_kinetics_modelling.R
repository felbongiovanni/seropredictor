source(here::here("functions/setup.r"))
# replace with:
# library(seropredictor)
# install_packages()


# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
longitudinal_data <- load()

# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_data(longitudinal_data)

# Step 3) declare the specific antigens you would like to model the antibody response to. Note that these must match exactly to the column names in the data frame.
selected_antigens <- c()
no_antigens <- length(selected_antigens)

# Step 4) specify the population-level prior mean and sd for LLPC half-life (dl), level of pre-existing antibodies (A0), and the increase of antibodies upon exposure (beta)
chosen_priors <- setNames(vector("list", no_antigens*6),
                          c(paste0("A", seq_len(no_antigens), "_dl_mean"),
                            paste0("A", seq_len(no_antigens), "_A0_mean"),
                            paste0("A", seq_len(no_antigens), "_beta_mean"),
                            paste0("A", seq_len(no_antigens), "_dl_SD"),
                            paste0("A", seq_len(no_antigens), "_A0_SD"),
                            paste0("A", seq_len(no_antigens), "_beta_SD")))

# Step 5) prepare data in format appropriate for Stan.
stan_data <- prepare_stan_data(longitudinal_data, selected_antigens, no_antigens)

# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
control_params <- list(adapt_delta = 0.8, max_treedepth = 10)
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
traceplot(stan_fit, pars = c())
pairs(stan_fit, pars = c())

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
plot_params <- c()
save_path <- here("results/plots/")
marginal_distributions(model_posteriors, plot_params, selected_antigens, save_path)

# Step 11) plot posterior predictive
ids_to_plot <- c()
antigens_to_plot <- c()
save_path <- here("results/plots/")

posterior_predictive(model_posteriors, stan_data, longitudinal_data, ids_to_plot, antigens_to_plot, save_path)

# Step 12) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("results/", no_antigens, "_antigens_model_diagnostics.rds")))
save(model_posteriors, file = here(paste0("results/", no_antigens, "_antigens_model_posteriors.rds")))














