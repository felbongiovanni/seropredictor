library(seropredictor)
install_packages()

# Load in the TSI data that we'll use to iterate through all individual results
load(here("case_studies/typhoid_data/est_TSI_longitudinal/data/TSI_data_Bangladesh_5_yo.rds"))
TSI_data <- TSI_data_5_yo
unique_ids <- unique(TSI_data$ID)

# For each unique individual and antigen combination
for (i in 1:length(unique_ids)) {
  model_diagnostics <- miceadds::load.Rdata2("case_studies/typhoid_data/results/",
                        paste0(unique_ids[i], "_2_Ig_model_diagnostics_longitudinal_TSI.rds"))

  model_posteriors <- miceadds::load.Rdata2("case_studies/typhoid_data/results/",
                                             paste0(unique_ids[i], "_2_Ig_model_posteriors_longitudinal_TSI.rds"))

  # Collect diagnostic info for model runs
  run_times <- rbind(run_times, model_diagnostics$comp_time)

  max_alpha_Rhat <- c(max_alpha_Rhat, model_diagnostics$summary_stats["alpha", "Rhat"])

  min_alpha_ESS <- c(min_alpha_ESS, model_diagnostics$summary_stats["alpha", "n_eff"])

  max_Rhat <- c(max_Rhat, max(model_diagnostics$summary_stats[, "Rhat"]))

  min_ESS <- c(min_ESS, min(model_diagnostics$summary_stats[, "n_eff"]))

  # Collect TSI estimates for each individual
  TSI_estimates <- rbind(TSI_estimates,
                         tibble(ID = unique_ids[i],
                                TSI_data %>%
                                  filter(ID %in% unique_ids[i]) %>%
                                  arrange(sample_time) %>%
                                  pull(sample_time) %>%
                                  setNames(paste0("sample_time_", seq_along(.))) %>%
                                  as_tibble_row(),
                                as.data.frame(model_posteriors$pred_TSI) %>%
                                  rename_with(~ paste0("alpha_", seq_along(.x)))))


  rm(list = ls()[grep("_model_", ls())])

}

min(min_alpha_ESS) # check the minimum effective sample size for alpha
max(max_alpha_Rhat) # check the maximum Rhat value for alpha
which(round(max_Rhat, 2) > 1.01) # check if any models did not have chains converge
which(min_ESS < 400) # check for low effective sample sizes
median(rowSums(run_times))/60 # check median model run time (in minutes)





