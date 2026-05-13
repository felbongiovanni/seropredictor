RNGkind("L'Ecuyer-CMRG")
set.seed(12345)

args <- commandArgs(trailingOnly = TRUE)
source(here::here("functions/setup.r"))
source(here::here("functions/stats_functions.r"))
source(here::here("functions/create_sim_data.r"))
source(here::here("functions/stan_output_sim_data.r"))

# should functions just be accessed by the library?


# Set the total number of antigens, the number of individuals in the longitudinal cohort, and the number of individuals to estimate TSI for (test individuals)
no_antigens <- 5
no_ind <- 50
no_test_ind <- 15

# Generate population-level and individual-level parameter values
pop_params <- generate_pop_params(no_antigens)
ind_params <- generate_ind_params(pop_params, no_ind)
ind_trajectories <- create_longitudinal_data(ind_params, no_ind)
test_ind_params <- generate_ind_params(pop_params, no_test_ind)
test_ind_trajectories <- create_longitudinal_data(test_ind_params, no_test_ind)

# Create tibble of cross-sectional data for test on
cross_sectional_data <- create_test_TSI_data(test_ind_trajectories, 1)

# Get ID of individual we are estimating TSI for. This is passed in through the job array index when run through bash script.
idx <- as.numeric(args[1])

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
                  A1_single_ab = cross_sectional_data %>%
                    filter(ID == idx) %>%
                    pull(A1_ab),
                  A2_single_ab = cross_sectional_data %>%
                    filter(ID == idx) %>%
                    pull(A2_ab),
                  A3_single_ab = cross_sectional_data %>%
                    filter(ID == idx) %>%
                    pull(A3_ab),
                  A4_single_ab = cross_sectional_data %>%
                    filter(ID == idx) %>%
                    pull(A4_ab),
                  A5_single_ab = cross_sectional_data %>%
                    filter(ID == idx) %>%
                    pull(A5_ab))

# Set sampler options for Stan
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- 4
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.9, max_treedepth = 12)

# Run stanfit
stan_fit <- rstan::stan(here::here("est_TSI_cross_sectional/stan_scripts/est_TSI_5_antigens.stan"),
                        data = stan_data,
                        iter = 20000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = FALSE,
                        init = list(list(delta = 100),
                                    list(delta = 150),
                                    list(delta = 200),
                                    list(delta = 300)))

# Extract diagnostics and results from stanfit
diagnostics <- stan_diagnostics(stan_fit)
stan_results <- rstan::extract(stan_fit)

# Define save path for results
save_path <- here::here("est_TSI_cross_sectional/results/sim_data/")

# Rename stan outputs to specific individual and antigen count
assign(paste0("ind_", idx, "_antigens_", no_antigens, "_model_results"),
       stan_results)
assign(paste0("ind_", idx, "_antigens_", no_antigens, "_model_diagnostics"),
       diagnostics)

save(list = paste0("ind_", idx, "_antigens_", no_antigens, "_model_results"),
     file = paste0(save_path,
                   "ind_", idx, "_antigens_", no_antigens, "_model_results.rds"))
save(list = paste0("ind_", idx, "_antigens_", no_antigens, "_model_diagnostics"  ),
    file = paste0(save_path,
                  "ind_", idx, "_antigens_", no_antigens, "_model_diagnostics.rds"))

message("Individual ", idx, " complete.")







