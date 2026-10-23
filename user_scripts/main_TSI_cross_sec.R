library(seropredictor)
install_packages()
set.seed(123)

# Important arguments for reading in job index from slurm job array (for parallelisation). If not using parallelisation with a HPC, these can be removed
args <- commandArgs(trailingOnly = TRUE)
idx <- as.numeric(args[1])


# Step 1) load your longitudinal data in the appropriate form for seropredictor. It is expected that prior to this data would have been cleaned and formatted correctly.
longitudinal_data <- miceadds::loadRdata2(filename = "longitudinal_data.rds",
                                          path = here("data"))
# Load cross-sectional data
cross_sec_data <- miceadds::loadRdata2(filename = "cross_sec_data.rds",
                                       path = here("data"))


# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_longitudinal_data(longitudinal_data)
check_TSI_data(cross_sec_data)


# Step 3) declare the specific antigens you would like to use to estimate TSI. Note that these must match exactly to the column names in the data frame.
selected_antigens <- c()
no_antigens <- length(selected_antigens)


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

chosen_priors$A1_dl_SD <- 0.35
chosen_priors$A2_dl_SD <- 0.35
chosen_priors$A3_dl_SD <- 0.35

chosen_priors$A1_A0_mean <- 2000
chosen_priors$A2_A0_mean <- 2000
chosen_priors$A3_A0_mean <- 2000

chosen_priors$A1_A0_SD <- 0.35
chosen_priors$A2_A0_SD <- 0.35
chosen_priors$A3_A0_SD <- 0.35

chosen_priors$A1_beta_mean <- 8000
chosen_priors$A2_beta_mean <- 8000
chosen_priors$A3_beta_mean <- 8000

chosen_priors$A1_beta_SD <- 0.25
chosen_priors$A2_beta_SD <- 0.25
chosen_priors$A3_beta_SD <- 0.25


# Step 5) prepare cross-sectional data in format appropriate for Stan. If using parallelisation to index by one individual at a time (therefore by one row at a time of the data frame), the cross-sectional data needs to be filtered as so:
selected_id <- cross_sec_data$ID[idx]
selected_time <- cross_sec_data$sample_time[idx]

filtered_cross_sec_data <- cross_sec_data %>%
  filter(ID == selected_id,
         sample_time == selected_time)
# and input this information into the function to create all data in the right format for Stan
stan_data <- prepare_stan_data_TSI(longitudinal_data, selected_antigens, no_antigens, chosen_priors, filtered_cross_sec_data)

# otherwise, if your data frame already contains the individual(s) that you wish to estimate TSI for and you do not need to filter, you can input your cross-sectional data straight into the function as so:
stan_data <- prepare_stan_data_TSI(longitudinal_data, selected_antigens, no_antigens, chosen_priors, cross_sec_data)
# if taking this approach, the TSI will be estimated for ALL individuals in the data frame


# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- 4
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

# note that by default this file path leads to the Stan script with a lognormal likelihood. For a gamma likelihood, simply change "lognormal" to "gamma"
stan_fit <- rstan::stan(file = here(paste0("stan_scripts/est_TSI_cross_sec/lognormal_likelihood/TSI_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 20000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 246,
                        init = list(list(delta = as.array(rep(100, stan_data$N_ind_TSI))),
                                    list(delta = as.array(rep(150, stan_data$N_ind_TSI))),
                                    list(delta = as.array(rep(200, stan_data$N_ind_TSI))),
                                    list(delta = as.array(rep(300, stan_data$N_ind_TSI)))))


# Step 7) check key diagnostics of Stan fit.
model_diagnostics <- stan_diagnostics(stan_fit)


# Step 8) extract posteriors.
model_posteriors <- rstan::extract(stan_fit)


# Step 9) check estimate of TSI against true TSI (if available)
model_posteriors$delta %>%
  as.data.frame() %>%
  setNames(stan_data$TSI_ids) %>%
  reshape2::melt() %>%
  setNames(c("ID", "delta")) %>%
  merge(cross_sec_data, by = "ID") %>%
  ggplot() +
  geom_density(aes(x = delta)) +
  geom_vline(data = cross_sec_data %>%
               filter(ID %in% stan_data$TSI_ids),
             aes(xintercept = sample_time),
             linetype = "dotted",
             colour = "blue") +
  theme_bw() +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=14),
        strip.text = element_text(size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  xlab("Time-since-infection (days)") +
  facet_wrap(ID ~ .)


# Step 12) save model posteriors and diagnostics.
save(model_diagnostics, file = here(paste0("case_studies/simulated_data/results/", no_antigens, "_antigens_model_diagnostics_cross_sec_TSI.rds")))
save(model_posteriors, file = here(paste0("case_studies/simulated_data/results/", no_antigens, "_antigens_model_posteriors_cross_sec_TSI.rds")))














