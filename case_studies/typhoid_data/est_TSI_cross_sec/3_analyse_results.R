library(seropredictor)
install_packages()

# Load in the TSI data that we'll use to iterate through all individual results
load(here("case_studies/typhoid_data/est_TSI_cross_sec/data/TSI_data_Bangladesh_5_yo.rds"))
TSI_data <- TSI_data_5_yo

# For each unique individual and antigen combination
for (i in 1:nrow(TSI_data)) {
  model_diagnostics <- miceadds::load.Rdata2("case_studies/typhoid_data/results/",
                        paste0(TSI_data$ID[i], "_2_Ig_model_diagnostics_cross_sec_TSI.rds"))

  model_posteriors <- miceadds::load.Rdata2("case_studies/typhoid_data/results/",
                                             paste0(TSI_data$ID[i], "_2_Ig_model_posteriors_cross_sec_TSI.rds"))

  # Collect diagnostic info for model runs
  run_times <- rbind(run_times, model_diagnostics$comp_time)

  max_alpha_Rhat <- c(max_alpha_Rhat, model_diagnostics$summary_stats["alpha", "Rhat"])

  min_alpha_ESS <- c(min_alpha_ESS, model_diagnostics$summary_stats["alpha", "n_eff"])

  max_Rhat <- c(max_Rhat, max(model_diagnostics$summary_stats[, "Rhat"]))

  min_ESS <- c(min_ESS, min(model_diagnostics$summary_stats[, "n_eff"]))

  # Collect TSI estimates for each individual
  TSI_estimates <- rbind(TSI_estimates,
                         tibble(alpha = model_posteriors$alpha,
                                ID = TSI_data$ID[i],
                                sample_time = TSI_data$sample_time[i]))


  rm(list = ls()[grep("_model_", ls())])

}

min(min_alpha_ESS) # check the minimum effective sample size for alpha
max(max_alpha_Rhat) # check the maximum Rhat value for alpha
which(round(max_Rhat, 2) > 1.01) # check if any models did not have chains converge
which(min_ESS < 400) # check for low effective sample sizes
median(rowSums(run_times))/60 # check median model run time (in minutes)





