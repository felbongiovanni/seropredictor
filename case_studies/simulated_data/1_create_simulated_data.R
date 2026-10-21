library(seropredictor)
install_packages()
RNGkind("L'Ecuyer-CMRG")
set.seed(2468)


# Set the total number of antigens, the number of individuals in the longitudinal cohort, and the number of individuals to estimate TSI for (test individuals)
no_antigens <- 5
no_ind <- 50
no_test_ind <- 200


# Generate population-level parameter values
pop_params <- generate_pop_params(no_antigens)
# Plot the antibody trajectories (without noise) using the population-level parameter values
plot_hypothetical_antigens(pop_params)


# Generate the individual-level parameter values for the no_ind in the longitudinal cohort
ind_params <- generate_ind_params(pop_params, no_ind)
# Create longitudinal data using individual-level parameter values
ind_trajectories <- create_longitudinal_data(ind_params, no_ind)
# Format data in correct long format
longitudinal_data <- tibble(ID = rep(1:no_ind, lengths((ind_trajectories[[1]][[1]]))),
                            sample_time = unlist(ind_trajectories[[1]][[2]]),
                            exposure_time = 0,
                            antigen_1 = unlist(ind_trajectories[[1]][[1]]),
                            antigen_2 = unlist(ind_trajectories[[2]][[1]]),
                            antigen_3 = unlist(ind_trajectories[[3]][[1]]),
                            antigen_4 = unlist(ind_trajectories[[4]][[1]]),
                            antigen_5 = unlist(ind_trajectories[[5]][[1]])) %>%
  group_by(ID) %>%
  mutate(exposure_time = replace(exposure_time, duplicated(exposure_time), NA))


# Generate individual-level parameter values for individuals to estimate TSI for
test_ind_params <- generate_ind_params(pop_params, no_test_ind)
# Create longitudinal data using individual-level parameter values
test_ind_trajectories <- create_longitudinal_data(test_ind_params, no_test_ind)
# Randomly select two samples for each individual
TSI_data <- create_test_TSI_data(test_ind_trajectories, 2)


# Save data
save(pop_params, file = here("case_studies/simulated_data/data/pop_params.rds"))
save(ind_params, file = here("case_studies/simulated_data/data/ind_params.rds"))
save(longitudinal_data, file = here("case_studies/simulated_data/data/longitudinal_data.rds"))
save(TSI_data, file = here("case_studies/simulated_data/data/TSI_data.rds"))








