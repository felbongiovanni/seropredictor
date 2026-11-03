library(seropredictor)
install_packages()

# Load in the grid with the different combinations of antigens/individuals that were used to estimate TSI
no_antigens <- 8
load(here(paste0("case_studies/falciparum_data/results/combo_grid_", no_antigens, "_antigens.rds")))
load(here(paste0("case_studies/falciparum_data/data/prim_inf_TSI_data.rds")))

# Initialise vectors to store model diagnostics and estimates
run_times <- tibble()
min_ESS <- c()
max_Rhat <- c()
min_alpha_ESS <- c()
max_alpha_Rhat <- c()
TSI_estimates <- tibble()


# For each unique individual and antigen combination
for (i in 1:nrow(combo_grid)) {
  model_diagnostics <- miceadds::load.Rdata2("case_studies/falciparum_data/results/",
                                             paste0("ind_", combo_grid$ID[i], "_", no_antigens, "_antigens_model_diagnostics_longitudinal_TSI.rds"))

  model_posteriors <- miceadds::load.Rdata2("case_studies/falciparum_data/results/",
                                            paste0("ind_", combo_grid$ID[i], "_", no_antigens, "_antigens_model_posteriors_longitudinal_TSI.rds"))

  # Collect diagnostic info for model runs
  run_times <- rbind(run_times, model_diagnostics$comp_time)

  max_alpha_Rhat <- c(max_alpha_Rhat, model_diagnostics$summary_stats["alpha", "Rhat"])

  min_alpha_ESS <- c(min_alpha_ESS, model_diagnostics$summary_stats["alpha", "n_eff"])

  max_Rhat <- c(max_Rhat, max(model_diagnostics$summary_stats[, "Rhat"], na.rm = T))

  min_ESS <- c(min_ESS, min(model_diagnostics$summary_stats[, "n_eff"], na.rm = T))

  # Collect TSI estimates for each individual
  TSI_estimates <- bind_rows(TSI_estimates,
                             tibble(ID = combo_grid$ID[i],
                                    TSI_data %>%
                                      filter(ID %in% combo_grid$ID[i]) %>%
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





