RNGkind("L'Ecuyer-CMRG")
set.seed(12345)

source(here::here("functions/setup.r"))
source(here::here("functions/stats_functions.r"))
source(here::here("functions/plot_hypothetical_antigens.r"))
source(here::here("functions/create_sim_data.r"))
source(here::here("functions/stan_output_sim_data.r"))

# Set the number of antigens and number of individuals in the longitudinal cohort
no_antigens <- 5
no_ind <- 50

# Generate population-level and individual-level parameter values
pop_params <- generate_pop_params(no_antigens)
plot_hypothetical_antigens(pop_params)
ind_params <- generate_ind_params(pop_params, no_ind)
ind_trajectories <- create_longitudinal_data(ind_params, no_ind)

# Set up data for Stan
stan_data <- list(N = length(unlist(ind_trajectories[[1]][[1]])),
                K = length(ind_trajectories[[1]][[1]]),
                A1_ab = unlist(ind_trajectories[[1]][[1]]),
                A2_ab = unlist(ind_trajectories[[2]][[1]]),
                A3_ab = unlist(ind_trajectories[[3]][[1]]),
                A4_ab = unlist(ind_trajectories[[4]][[1]]),
                A5_ab = unlist(ind_trajectories[[5]][[1]]),
                times = unlist(ind_trajectories[[1]][[2]]),
                size_data = lengths((ind_trajectories[[1]][[1]])),
                taus = rep(0, length(ind_trajectories[[1]][[1]])),
                yrep_times = seq(0, max(unlist(ind_trajectories[[1]][[2]]))+10, 20),
                N_yrep = length(seq(0, max(unlist(ind_trajectories[[1]][[2]]))+10, 20)))

# Set sampler options for Stan
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- 4
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8, max_treedepth = 10)

# Run stanfit
stan_fit <- rstan::stan(here::here("kinetics_modelling/kinetics_modelling_all_antigens.stan"),
                        data = stan_data,
                        iter = 20000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = FALSE)

# Extract diagnostics and results from stanfit
diagnostics <- stan_diagnostics(stan_fit)
stan_results <- rstan::extract(stan_fit)

# Set up labels for population-level parameters for plotting
math_names <- as_labeller(c("A0_mu" = "mu[A[0]]",
  "beta_mu" = "mu[beta]",
  "rho_mu" = "mu[rho]",
  "da_mu" = "mu[d[a]]",
  "ds_mu" = "mu[d[s]]",
  "dl_mu" = "mu[d[l]]",
  "A0_sd" = "sigma[A[0]]",
  "beta_sd" = "sigma[beta]",
  "rho_sd" = "sigma[rho]",
  "da_sd" = "sigma[d[a]]",
  "ds_sd" = "sigma[d[s]]",
  "dl_sd" = "sigma[d[l]]"),
  default = label_parsed)

# Plot posterior estimates for population-level parameters against true values
pop_means_plot(stan_results, math_names)
pop_sd_plot(stan_results, math_names)

