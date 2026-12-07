## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----setup, include = FALSE---------------------------------------------------
devtools::document()
library(seropredictor)
install_packages()

## -----------------------------------------------------------------------------
typhoid_data_raw <- read.csv(here("case_studies/typhoid_data/data/TypoidCaseData_github_09.30.21.csv"))
head(typhoid_data_raw)

## -----------------------------------------------------------------------------
typhoid_data <- typhoid_data_raw %>%
  filter(!is.na(TimeInDays_visit3),
         bldculres == "typhi") %>%
  mutate(age_range = case_when(age < 5 ~ "< 5 yo",
                               age >= 5 & age <= 15 ~ "5-15 yo",
                               age > 15 ~ "> 15 yo"))

## -----------------------------------------------------------------------------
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

## -----------------------------------------------------------------------------
reinf_ids <- longitudinal_data %>%
  group_by(ID) %>%
  arrange(ID, sample_time) %>%
  filter(((HlyE_IgG > 3*lag(HlyE_IgG) & HlyE_IgA > 3*lag(HlyE_IgA)) | (LPS_IgG > 3*lag(LPS_IgG) & LPS_IgA > 3*lag(LPS_IgA)) |
            (HlyE_IgG > 3*lag(HlyE_IgG) & LPS_IgG > 3*lag(LPS_IgG)) | (HlyE_IgA > 3*lag(HlyE_IgA) & LPS_IgA > 3*lag(LPS_IgA))) & sample_time > 100) %>%
  pull(ID) %>%
  unique()

longitudinal_data <- longitudinal_data %>%
  filter(!ID %in% reinf_ids)

## -----------------------------------------------------------------------------
longitudinal_data_5_yo <- longitudinal_data %>%
  filter(Country == "Bangladesh",
         age_range == "< 5 yo") %>%
  select(-c(Country, age_range))

longitudinal_data_5_15_yo <- longitudinal_data %>%
  filter(Country == "Bangladesh",
         age_range == "5-15 yo") %>%
  select(-c(Country, age_range))

## -----------------------------------------------------------------------------
TSI_data <- typhoid_data_raw %>%
  group_by(index_id) %>%
  filter(bldculres == "typhi") %>%
  mutate(age_range = case_when(age < 5 ~ "< 5 yo",
                               age >= 5 & age <= 15 ~ "5-15 yo",
                               age > 15 ~ "> 15 yo"))

set.seed(1234)
# Filter for two samples per individual that have a sample time between 14--600 days
TSI_data_5_yo <- TSI_data %>%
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
  filter(n() > 1) %>%
  arrange(ID, sample_time) %>%
  select(-c(Country, age_range))


TSI_data_5_15_yo <- TSI_data %>%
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
         age_range == "5-15 yo") %>%
  group_by(ID) %>%
  filter(n() > 1) %>%
  arrange(ID, sample_time) %>%
  select(-c(Country, age_range))

## -----------------------------------------------------------------------------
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

## -----------------------------------------------------------------------------
idx <- 1

selected_id <- unique(TSI_data_5_15_yo$ID)[idx]

filtered_TSI_data <- TSI_data_5_15_yo %>%
  filter(ID == selected_id)

filtered_longitudinal_data <- longitudinal_data_5_15_yo %>%
  filter(ID != selected_id)

stan_data <- prepare_stan_data_typhoid_data_TSI(filtered_longitudinal_data, chosen_priors, selected_id, NA, filtered_TSI_data)

head(stan_data)

## -----------------------------------------------------------------------------
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_chains <- 4
n_cores <- n_chains
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.95,
                       max_treedepth = 12)

## ----eval = FALSE-------------------------------------------------------------
# stan_fit <- rstan::stan(file = here("case_studies/typhoid_data/est_TSI_longitudinal/est_TSI_2_antigens_2_Ig_longitudinal.stan"),
#                         data = stan_data,
#                         iter = 30000,
#                         warmup = 10000,
#                         control = control_params,
#                         chains = 4,
#                         save_warmup = TRUE,
#                         seed = 456,
#                         init = list(list(delta = 100),
#                                     list(delta = 150),
#                                     list(delta = 200),
#                                     list(delta = 300)))

## ----echo = FALSE-------------------------------------------------------------
load(here("case_studies/typhoid_data/est_TSI_longitudinal/results/indx107_longitudinal_TSI_model_fit.rds"))

## -----------------------------------------------------------------------------
model_diagnostics <- stan_diagnostics(stan_fit)

## ----fig.width=8, fig.height=5, out.width="90%", message = FALSE, dpi = 300----
model_posteriors <- rstan::extract(stan_fit)

# True TSI:
filtered_TSI_data$sample_time

# Mean TSI for each sample:
colMeans(model_posteriors$pred_TSI)

# Median TSI for each sample:
matrixStats::colMedians(model_posteriors$pred_TSI)

# 95% credible interval for each sample: 
apply(model_posteriors$pred_TSI, 2, bayestestR::ci)

model_posteriors$pred_TSI %>%
  as.data.frame() %>%
  reshape2::melt() %>%
  mutate(ID = rep(stan_data$TSI_ids, stan_data$LLD_size)[match(variable, unique(variable))]) %>%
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

## ----echo = FALSE-------------------------------------------------------------
load(here("case_studies/typhoid_data/est_TSI_longitudinal/results/typhoid_longitudinal_TSI_estimates.rds"))

typhoid_longitudinal_TSI_estimates <- typhoid_longitudinal_TSI_estimates %>% 
  rename("alpha" = "delta") %>% 
  filter(data == "Typhoid (5-15 y.o.)")

## -----------------------------------------------------------------------------
head(typhoid_longitudinal_TSI_estimates)

## ----fig.width=13, fig.height=7, out.width="95%", dpi = 300-------------------
typhoid_longitudinal_TSI_estimates %>% 
  group_by(ID, analysis, sample_time, data) %>% 
  reframe(med = median(alpha)) %>% 
  mutate(analysis = factor(analysis, levels = c("Uninformative prior",
                                                "Normal prior",
                                                "Gamma prior"))) %>% 
  ggplot() +
  geom_line(aes(x = sample_time, 
                y = sample_time, 
                linetype = "Reference\nline for\ntrue TSI"), 
            linewidth = 1) +
  geom_point(aes(x = sample_time, 
                 y = med, 
                 group = ID, 
                 shape = "Posterior\nmedian\nof TSI"), 
             colour = "blue", 
             size = 4, 
             alpha = 0.3) +
  geom_segment(aes(x = sample_time, 
                   xend = sample_time, 
                   y = sample_time, 
                   yend = med, 
                   group = ID),
               linetype = "dashed", 
               colour = "blue", 
               alpha = 0.3) + 
  scale_y_continuous(n.breaks = 7) +
  scale_x_continuous(n.breaks = 8) +
  xlab("True time-since-infection (days)") +
  ylab("Estimated time-since-infection (days)") +
  theme_bw() +
  theme(axis.text=element_text(size=15),
        axis.title.y=element_text(margin = margin(r = 10)),
        axis.title=element_text(size=17),
        legend.box.margin = margin(r = 20),
        strip.text = element_text(size=17), 
        legend.text=element_text(size=17),
        legend.title=element_blank(),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.tag = element_text(size = 20, face = "bold"),
        panel.spacing.x = unit(5, "mm")) +
  facet_grid(data ~ analysis)


## -----------------------------------------------------------------------------
# continuous ranked probability score
typhoid_longitudinal_TSI_estimates %>% 
  mutate(TSI_class = cut(sample_time,
                         breaks = c(0, 365, Inf),
                         labels = c("< 12 months",
                                    ">= 12 months"))) %>% 
  group_by(data, analysis, ID, sample_time, TSI_class) %>%
  reframe(
    crps_score = scoringRules::crps_sample(
      y = unique(sample_time), 
      dat = alpha)) %>% 
  group_by(TSI_class, analysis) %>% 
  reframe(
    crps = mean(crps_score)
  ) %>% 
  ungroup() %>% 
  arrange(crps)

# bias score
typhoid_longitudinal_TSI_estimates %>% 
  mutate(TSI_class = cut(sample_time,
                         breaks = c(0, 365, Inf),
                         labels = c("< 12 months",
                                    ">= 12 months"))) %>% 
  group_by(data, analysis, ID, sample_time, TSI_class) %>% 
  reframe(bias = scoringutils::bias_sample(observed = unique(sample_time),
                                    predicted = matrix(alpha, nrow = 1))) %>% 
  ungroup() %>% 
  group_by(TSI_class, analysis) %>%
  reframe(
    bias = mean(bias)
  ) %>% 
  arrange(bias)

## ----fig.width=13, fig.height=7, out.width="95%", dpi = 300-------------------
typhoid_longitudinal_TSI_estimates %>% 
  group_by(ID, analysis, sample_time, data) %>% 
  reframe(med = median(alpha),
          CI_width = unlist(bayestestR::ci(alpha))[3] - unlist(bayestestR::ci(alpha))[2]) %>% 
  mutate(analysis = factor(analysis, levels = c("Uninformative prior",
                                                "Normal prior",
                                                "Gamma prior"))) %>% 
  ggplot() + 
  geom_point(aes(x = med, 
                 y = CI_width),
             size = 2) +
  facet_wrap(analysis ~ .) +
  ylab("Width of 95% credible interval (days)") +
  xlab("Median estimated time-since-infection (days)") +
  theme_bw() +
  theme(axis.text=element_text(size=15),
        axis.title.y=element_text(margin = margin(r = 10)),
        axis.title=element_text(size=17),
        legend.box.margin = margin(r = 20),
        strip.text = element_text(size=17), 
        legend.text=element_text(size=17),
        legend.title=element_blank(),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        plot.tag = element_text(size = 20, face = "bold"),
        panel.spacing.x = unit(5, "mm"))


