install_packages()
set.seed(1234)

### typhoid data ###
# separate longitudinal from cross-sectional

typhoid_data <- read.csv(here("kinetics_modelling/typhoid_data/data/TypoidCaseData_github_09.30.21.csv"))

typhoid_data <- typhoid_data %>%
  filter(!is.na(TimeInDays_visit3),
         bldculres == "typhi") %>%
  mutate(age_range = case_when(age < 5 ~ "< 5 yo",
                               age >= 5 & age <= 15 ~ "5-15 yo",
                               age > 15 ~ "> 15 yo"))

cross_sec_typhoid <- typhoid_data %>%
  group_by(index_id) %>%
  filter(bldculres == "typhi") %>%
  mutate(age_range = case_when(age < 5 ~ "< 5 yo",
                               age >= 5 & age <= 15 ~ "5-15 yo",
                               age > 15 ~ "> 15 yo"))

longitudinal_data <- typhoid_data %>%
  pivot_longer(-c(index_id, age, Country, bldculres, Hospitalized, reinf_obs, age_range),
             names_to = c(".value", "visit"),
             names_pattern = "(.*)(_visit\\d)",
             values_drop_na = TRUE) %>%
  mutate(visit = as.numeric(str_extract(visit, "(?<=_visit)\\d+"))) %>%
  rename("sample_time" = "TimeInDays",
         "ID" = "index_id") %>%
  mutate(exposure_time = 0) %>%
  group_by(ID) %>%
  mutate(exposure_time = replace(exposure_time, duplicated(exposure_time), NA)) %>%
  select(-c(age, bldculres, Hospitalized, reinf_obs, visit, MP_IgA, MP_IgG, Vi_IgG)) %>%
  relocate(c(sample_time, exposure_time), .after = ID) %>%
  filter(!if_all(c(HlyE_IgA, HlyE_IgG, LPS_IgA, LPS_IgG), is.na))

# filter out reinfections
reinf_ids <- longitudinal_data %>%
  group_by(ID) %>%
  arrange(ID, sample_time) %>%
  filter((HlyE_IgG > 3*lag(HlyE_IgG) | LPS_IgG > 3*lag(LPS_IgG) | HlyE_IgA > 3*lag(HlyE_IgA) | LPS_IgA > 3*lag(LPS_IgA)) & sample_time > 100) %>%
  pull(ID) %>%
  unique()

longitudinal_data <- longitudinal_data %>%
  filter(!ID %in% reinf_ids)

# table(longitudinal_data$Country, longitudinal_data$age_range)

longitudinal_data <- longitudinal_data %>%
  filter(Country == "Bangladesh",
         age_range == "< 5 yo") %>%
  select(-c(Country, age_range))

cross_sec_data <- cross_sec_typhoid %>%
  pivot_longer(-c(index_id, age, Country, bldculres, Hospitalized, reinf_obs, age_range),
               names_to = c(".value", "visit"),
               names_pattern = "(.*)(_visit\\d)",
               values_drop_na = TRUE) %>%
  mutate(visit = as.numeric(str_extract(visit, "(?<=_visit)\\d+"))) %>%
  rename("sample_time" = "TimeInDays",
         "ID" = "index_id") %>%
  select(-c(age, bldculres, Hospitalized, reinf_obs, visit, MP_IgA, MP_IgG, Vi_IgG)) %>%
  relocate(sample_time, .after = ID) %>%
  filter(!if_any(c(HlyE_IgA, HlyE_IgG, LPS_IgA, LPS_IgG), is.na)) %>%
  filter(sample_time > 14 & sample_time < 600) %>%
  group_by(ID) %>%
  slice_sample(n = 2, replace = FALSE) %>%
  ungroup() %>%
  filter(Country == "Bangladesh",
         age_range == "< 5 yo") %>%
  group_by(ID) %>%
  filter(n() > 1)

# Step 4) specify the population-level prior mean and sd for LLPC half-life (d_l), level of pre-existing antibodies (A_0), and the increase of antibodies upon exposure (beta)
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

selected_id <- cross_sec_data$ID[idx]
selected_time <- cross_sec_data$sample_time[idx]

# Step 5) prepare data in format appropriate for Stan.
stan_data <- prepare_stan_data_typhoid_data_TSI(longitudinal_data, chosen_priors, selected_id, selected_time, cross_sec_data)

# Step 6) run Stan model. Users are welcome to change iterations/warmup and sampler parameters as they see fit.
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_cores <- 4
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.95,
                       max_treedepth = 12)

stan_fit <- rstan::stan(file = here("est_TSI_cross_sectional/typhoid_data/est_TSI_2_antigens_2_Ig.stan"),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 2,
                        save_warmup = FALSE)


model_diagnostics <- stan_diagnostics(stan_fit)
model_posteriors <- rstan::extract(stan_fit)


ids_to_plot <- sample(unique(longitudinal_data$ID), 5)
antigens_to_plot <- c("HlyE_IgG", "HlyE_IgA", "LPS_IgG", "LPS_IgA")
save_path <- here("kinetics_modelling/typhoid_data/")
file_name <- "posterior_predictives"

posterior_predictive_typhoid(model_posteriors, stan_data, longitudinal_data, ids_to_plot, antigens_to_plot, save_path, file_name)

