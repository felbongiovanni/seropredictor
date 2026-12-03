library(seropredictor)
install_packages()
set.seed(123)

# Important arguments for reading in job index from slurm job array (for parallelisation)
args <- commandArgs(trailingOnly = TRUE)
idx <- as.numeric(args[1])


# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
load(here("case_studies/simulated_data/data/longitudinal_data.rds"))
colnames(longitudinal_data)[4:ncol(longitudinal_data)] <- c("protein_1", "protein_2", "protein_3", "protein_4", "protein_5")
# Load cross-sectional data
load(here("case_studies/simulated_data/data/TSI_data.rds"))
colnames(TSI_data)[3:ncol(TSI_data)] <- c("protein_1", "protein_2", "protein_3", "protein_4", "protein_5")


# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_longitudinal_data(longitudinal_data)
check_TSI_data(TSI_data)


# Step 3) declare the specific antigens you would like to use to estimate TSI. Note that these must match exactly to the column names in the data frame.
no_antigens <- 5
combo_grid <- generate_combo_grid(colnames(TSI_data)[3:ncol(TSI_data)], no_antigens, TSI_data) %>%
  distinct(pick(ID, colnames(.)[1:no_antigens]))
selected_antigens <- unlist(combo_grid[idx, paste0("antigen_", 1:no_antigens)])


# Step 4) specify the population-level prior mean and sd for LLPC half-life (d_l), level of pre-existing antibodies (A_0), and the increase of antibodies upon exposure (beta)
chosen_priors <- setNames(vector("list", no_antigens*6),
                          c(paste0("A", seq_len(no_antigens), "_dl_mean"),
                            paste0("A", seq_len(no_antigens), "_A0_mean"),
                            paste0("A", seq_len(no_antigens), "_beta_mean"),
                            paste0("A", seq_len(no_antigens), "_dl_SD"),
                            paste0("A", seq_len(no_antigens), "_A0_SD"),
                            paste0("A", seq_len(no_antigens), "_beta_SD")))

chosen_priors$A1_dl_mean <- 150
chosen_priors$A2_dl_mean <- 150
chosen_priors$A3_dl_mean <- 150
chosen_priors$A4_dl_mean <- 150
chosen_priors$A5_dl_mean <- 150

chosen_priors$A1_dl_SD <- 0.35
chosen_priors$A2_dl_SD <- 0.35
chosen_priors$A3_dl_SD <- 0.35
chosen_priors$A4_dl_SD <- 0.35
chosen_priors$A5_dl_SD <- 0.35

chosen_priors$A1_A0_mean <- 2000
chosen_priors$A2_A0_mean <- 2000
chosen_priors$A3_A0_mean <- 2000
chosen_priors$A4_A0_mean <- 2000
chosen_priors$A5_A0_mean <- 2000

chosen_priors$A1_A0_SD <- 0.35
chosen_priors$A2_A0_SD <- 0.35
chosen_priors$A3_A0_SD <- 0.35
chosen_priors$A4_A0_SD <- 0.35
chosen_priors$A5_A0_SD <- 0.35

chosen_priors$A1_beta_mean <- 8000
chosen_priors$A2_beta_mean <- 8000
chosen_priors$A3_beta_mean <- 8000
chosen_priors$A4_beta_mean <- 8000
chosen_priors$A5_beta_mean <- 8000

chosen_priors$A1_beta_SD <- 0.25
chosen_priors$A2_beta_SD <- 0.25
chosen_priors$A3_beta_SD <- 0.25
chosen_priors$A4_beta_SD <- 0.25
chosen_priors$A5_beta_SD <- 0.25


# Step 5) prepare data in format appropriate for Stan.
selected_id <- combo_grid$ID[idx]

filtered_TSI_data <- TSI_data %>%
  filter(ID %in% selected_id)

stan_data <- prepare_stan_data_TSI(longitudinal_data, selected_antigens, no_antigens, chosen_priors, filtered_TSI_data)


# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- 4
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

stan_fit <- rstan::stan(file = here(paste0("stan_scripts/est_TSI_longitudinal/gamma_likelihood/TSI_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 246,
                        init = list(list(alpha = as.array(rep(100, stan_data$N_ind_TSI))),
                                    list(alpha = as.array(rep(150, stan_data$N_ind_TSI))),
                                    list(alpha = as.array(rep(200, stan_data$N_ind_TSI))),
                                    list(alpha = as.array(rep(300, stan_data$N_ind_TSI)))))


# Step 7) check key diagnostics of Stan fit.
model_diagnostics <- stan_diagnostics(stan_fit)


# Step 8) extract posteriors.
model_posteriors <- rstan::extract(stan_fit)


# Step 9) check estimate of TSI against true TSI
model_posteriors$pred_TSI %>%
  as.data.frame() %>%
  reshape2::melt() %>%
  mutate(ID = rep(stan_data$TSI_ids, stan_data$LLD_size_data)[match(variable, unique(variable))]) %>%
  rename("alpha" = "value") %>%
  merge(filtered_TSI_data, by = "ID") %>%
  ggplot() +
  geom_density(aes(x = alpha, fill = variable),
               colour = "white", alpha = 0.5) +
  geom_vline(data = filtered_TSI_data,
             aes(xintercept = sample_time),
             linetype = "dotted",
             colour = "black") +
  theme_bw() +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        strip.text = element_text(size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none") +
  xlab("Time-since-infection (days)") +
  facet_wrap(ID ~ .)


# Step 10) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("case_studies/simulated_data/results/ind_", selected_id, "_", no_antigens, "_antigens_model_diagnostics_cross_sec_TSI.rds")))
save(model_posteriors, file = here(paste0("case_studies/simulated_data/results/ind_", selected_id, "_", no_antigens, "_antigens_model_posteriors_cross_sec_TSI.rds")))














