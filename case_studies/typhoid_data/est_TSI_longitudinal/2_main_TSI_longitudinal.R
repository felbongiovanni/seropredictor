library(seropredictor)
install_packages()
set.seed(123)

# Important arguments for reading in job index from slurm job array (for parallelisation)
args <- commandArgs(trailingOnly = TRUE)
idx <- as.numeric(args[1])


# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
load(here("case_studies/typhoid_data/data/longitudinal_data_Bangladesh_5_yo.rds"))
longitudinal_data <- longitudinal_data_5_yo
# Load cross-sectional data
load(here("case_studies/typhoid_data/est_TSI_longitudinal/data/TSI_data_Bangladesh_5_yo.rds"))
TSI_data <- TSI_data_5_yo


# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_longitudinal_data(longitudinal_data)
check_TSI_data(TSI_data)


# Step 3) specify the population-level prior mean and sd for LLPC half-life (d_l), level of pre-existing antibodies (A_0), and the increase of antibodies upon exposure (beta)
chosen_priors <- list()

chosen_priors$HlyE_IgG_dl_mean <- 250
chosen_priors$HlyE_IgG_dl_SD <- 0.2
chosen_priors$LPS_IgG_dl_mean <- 250
chosen_priors$LPS_IgG_dl_SD <- 0.2
chosen_priors$HlyE_IgA_dl_mean <- 250
chosen_priors$HlyE_IgA_dl_SD <- 0.2
chosen_priors$LPS_IgA_dl_mean <- 250
chosen_priors$LPS_IgA_dl_SD <- 0.2

chosen_priors$HlyE_IgG_A0_mean <- 10
chosen_priors$HlyE_IgG_A0_SD <- 0.3
chosen_priors$LPS_IgG_A0_mean <- 10
chosen_priors$LPS_IgG_A0_SD <- 0.3
chosen_priors$HlyE_IgA_A0_mean <- 10
chosen_priors$HlyE_IgA_A0_SD <- 0.3
chosen_priors$LPS_IgA_A0_mean <- 10
chosen_priors$LPS_IgA_A0_SD <- 0.3

chosen_priors$HlyE_IgG_beta_mean <- 20
chosen_priors$HlyE_IgG_beta_SD <- 0.3
chosen_priors$LPS_IgG_beta_mean <- 20
chosen_priors$LPS_IgG_beta_SD <- 0.3
chosen_priors$HlyE_IgA_beta_mean <- 20
chosen_priors$HlyE_IgA_beta_SD <- 0.3
chosen_priors$LPS_IgA_beta_mean <- 20
chosen_priors$LPS_IgA_beta_SD <- 0.3


# Step 4) prepare data in format appropriate for Stan.
selected_id <- unique(TSI_data$ID)[idx]

filtered_TSI_data <- TSI_data %>%
  filter(ID == selected_id)

filtered_longitudinal_data <- longitudinal_data %>%
  filter(ID != selected_id)

stan_data <- prepare_stan_data_typhoid_data_TSI(filtered_longitudinal_data, chosen_priors, selected_id, NA, filtered_TSI_data)


# Step 5) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- 4
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.95,
                       max_treedepth = 12)

stan_fit <- rstan::stan(file = here("case_studies/typhoid_data/est_TSI_longitudinal/est_TSI_2_antigens_2_Ig_longitudinal.stan"),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 456,
                        init = list(list(delta = 100),
                                    list(delta = 150),
                                    list(delta = 200),
                                    list(delta = 300)))


# Step 6) check key diagnostics of Stan fit.
model_diagnostics <- stan_diagnostics(stan_fit)


# Step 7) extract posteriors.
model_posteriors <- rstan::extract(stan_fit)


# Step 8) check estimate of TSI against true TSI
model_posteriors$pred_TSI %>%
  as.data.frame() %>%
  reshape2::melt() %>%
  mutate(ID = stan_data$TSI_ids) %>%
  rename("alpha" = "value") %>%
  merge(filtered_TSI_data, by = "ID") %>%
  ggplot() +
  geom_density(aes(x = alpha, fill = variable),
               colour = "white", alpha = 0.5) +
  geom_vline(data = filtered_TSI_data,
             aes(xintercept = sample_time),
             linetype = "dotted",
             colour = "blue") +
  theme_bw() +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        strip.text = element_text(size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none") +
  xlab("Time-since-infection (days)") +
  facet_wrap(ID ~ .)


# Step 9) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("case_studies/typhoid_data/results/", selected_id, "_2_Ig_model_diagnostics_longitudinal_TSI.rds")))
save(model_posteriors, file = here(paste0("case_studies/typhoid_data/results/", selected_id, "_2_Ig_model_posteriors_longitudinal_TSI.rds")))














