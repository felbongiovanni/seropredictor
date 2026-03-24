RNGkind("L'Ecuyer-CMRG")
set.seed(12345)

source(here::here("functions/setup.r"))
source(here::here("functions/stats_functions.r"))
source(here::here("functions/create_sim_data.r"))
source(here::here("functions/stan_output_sim_data.r"))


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

cross_sectional_data <- create_test_TSI_data(test_ind_trajectories, 1)



