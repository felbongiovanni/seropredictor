library(seropredictor)
install_packages()
set.seed(13579)


# Set the total number of antigens, the number of individuals in the longitudinal cohort, and the number of individuals to estimate TSI for (test individuals)
no_antigens <- 5
no_ind <- 50
no_test_ind <- 200

# Generate population-level and individual-level parameter values for longitudinal and cross-sectional data
pop_params <- generate_pop_params(no_antigens)
ind_params <- generate_ind_params(pop_params, no_ind)
ind_trajectories <- create_longitudinal_data(ind_params, no_ind)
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

test_ind_params <- generate_ind_params(pop_params, no_test_ind)
test_ind_trajectories <- create_longitudinal_data(test_ind_params, no_test_ind)
set.seed(4970)
cross_sec_data <- create_test_TSI_data(test_ind_trajectories, 2)
cross_sec_data <- cross_sec_data %>%
  group_by(ID) %>%
  slice_sample(n = 1, replace = FALSE)

# Save data
save(pop_params, file = here("est_TSI_cross_sectional/simulated_data/data/pop_params.rds"))
save(ind_params, file = here("est_TSI_cross_sectional/simulated_data/data/ind_params.rds"))
save(test_ind_params, file = here("est_TSI_cross_sectional/simulated_data/data/test_ind_params.rds"))
save(longitudinal_data, file = here("est_TSI_cross_sectional/simulated_data/data/longitudinal_data.rds"))
save(cross_sec_data, file = here("est_TSI_cross_sectional/simulated_data/data/cross_sec_data.rds"))




