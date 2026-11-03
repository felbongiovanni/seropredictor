library(seropredictor)
install_packages()
set.seed(123)

# Important arguments for reading in job index from slurm job array (for parallelisation)
args <- commandArgs(trailingOnly = TRUE)
idx <- as.numeric(args[1])

# Down-selected antigens to include
down_selected_antigens <- c(
  "GAMA",
  "PTEX150",
  "MSP8",
  "PF3D7_1136200",
  "PF3D7_0206200",
  "MSP10",
  "PFSEA1",
  "PF10_0166",
  "MSRP4",
  "ASP",
  "MSP1_19",
  "EBA175",
  "AMA1"
)


# Step 1) load longitudinal data in the appropriate form for seropredictor
load(here("case_studies/falciparum_data/data/prev_exp_longitudinal.rds"))
longitudinal_data <- prev_exp %>%
  select(ID, sample_time, exposure_time, all_of(down_selected_antigens))
# Needed for priors
load(here("case_studies/falciparum_data/data/neg_controls.rds"))
# Load cross-sectional data
load(here("case_studies/falciparum_data/est_TSI_cross_sec/data/prev_exp_TSI_data.rds"))
cross_sec_data <- prev_exp_TSI_data %>%
  select(ID, sample_time, all_of(down_selected_antigens))


# Step 2) data will be checked to confirm it is in the correct format. If no warning message comes up, it has passed checks.
check_longitudinal_data(longitudinal_data)
check_TSI_data(cross_sec_data)


# Step 3) declare the specific antigens to use to estimate TSI. If wanting to assess best antigen combination, we can create a combination grid of antigens to (painstakingly) test, e.g.,

# no_antigens <- 2
# combo_grid <- generate_combo_grid(colnames(cross_sec_data)[3:ncol(cross_sec_data)], no_antigens, cross_sec_data)

# for two antigens alone this is 3744 rows!

# for simplicity, we will just work through the example of our top ten antigens for the previously exposed cohort
selected_antigens <- c("GAMA", "PTEX150", "MSP10", "PF3D7_1136200", "MSP1_19", "MSP8", "MSRP4", "PF3D7_0206200", "PF10_0166", "PFSEA1")
no_antigens <- length(selected_antigens)


# Step 4) specify the population-level prior mean for the level of pre-existing antibodies for each antigen, informed by the mean antibody titre for the negative controls
chosen_priors <- list()

for (i in 1:no_antigens) {
  chosen_priors[[paste0("A", i, "_A0_mean")]] <- neg_controls %>%
    filter(antigen == selected_antigens[i]) %>%
    pull(MFI) %>%
    mean()
}


# Step 5) prepare data in format appropriate for Stan.
selected_id <- cross_sec_data$ID[idx]
selected_time <- cross_sec_data$sample_time[idx]

filtered_LD <- longitudinal_data %>%
  filter(ID != selected_id)

filtered_TSI_data <- cross_sec_data %>%
  filter(ID == selected_id,
         sample_time == selected_time)

stan_data <- prepare_stan_data_TSI(filtered_LD, selected_antigens, no_antigens, chosen_priors, filtered_TSI_data)

# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- parallelly::availableCores()-1
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

stan_fit <- rstan::stan(file = here(paste0("case_studies/falciparum_data/est_TSI_cross_sec/Pf_TSI_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 246,
                        init = list(list(alpha = 100),
                                    list(alpha = 150),
                                    list(alpha = 200),
                                    list(alpha = 300)))

# Step 7) check key diagnostics of Stan fit.
model_diagnostics <- stan_diagnostics(stan_fit)


# Step 8) extract posteriors.
model_posteriors <- rstan::extract(stan_fit)


# Step 9) check estimate of TSI against true TSI
model_posteriors$alpha %>%
  as.data.frame() %>%
  setNames(stan_data$TSI_ids) %>%
  reshape2::melt() %>%
  setNames(c("ID", "alpha")) %>%
  merge(filtered_TSI_data, by = "ID") %>%
  ggplot() +
  geom_density(aes(x = alpha)) +
  geom_vline(data = filtered_TSI_data,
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
save(model_diagnostics, file = here(paste0("case_studies/falciparum_data/results/ind_", selected_id, "_", no_antigens, "_antigens_model_diagnostics_cross_sec_TSI.rds")))
save(model_posteriors, file = here(paste0("case_studies/falciparum_data/results/ind_", selected_id, "_", no_antigens, "_antigens_model_posteriors_cross_sec_TSI.rds")))














