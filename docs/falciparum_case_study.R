## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----setup, include = FALSE---------------------------------------------------
devtools::document()
library(seropredictor)
install_packages()

## ----warning = FALSE----------------------------------------------------------
falciparum_data <- read_excel(here("case_studies/falciparum_data/data/yman_falciparum_data.xlsx"))

falciparum_data %>% 
  select(study_idn, exposure, antigen, t_d, MFI, log_MFI) %>% 
  head()

## -----------------------------------------------------------------------------
# Separate the negative controls
neg_controls <- falciparum_data %>%
  filter(exposure == "Neg. control")

# Remove unnecessary columns from negative controls
neg_controls <- neg_controls %>%
  select(antigen, MFI) %>%
  mutate_at("MFI", as.numeric)

falciparum_data <- falciparum_data %>%
  group_by(study_idn, antigen) %>%
  filter(n() > 1) # filter for individuals with more than one sample

# Separate the primary infected individuals
prim_inf <- falciparum_data %>%
  filter(exposure == "Primary infected")

# Separate the previously exposed individuals
prev_exp <- falciparum_data %>%
  filter(exposure == "Previously exposed")

## -----------------------------------------------------------------------------
# Format primary infected cohort data as needed for modelling
prim_inf <- prim_inf %>%
  select(study_idn, t_d, antigen, MFI) %>% # select relevant columns
  mutate_at("MFI", as.numeric) %>%
  pivot_wider(id_cols = c("study_idn", "t_d"), # pivot the dataset to become wider
              names_from = antigen,
              values_from = MFI) %>%
  arrange(study_idn, t_d) %>%
  mutate(exposure_time = 0) %>% # add exposure time (we assume that exposure
  # occurs at study enrolment at t = 0)
  group_by(study_idn) %>%
  mutate(exposure_time = replace(exposure_time, duplicated(exposure_time), NA)) %>%
  rename(c("ID" = "study_idn",
           "sample_time" = "t_d")) %>% # rename columns appropriately
  relocate(exposure_time, .after = sample_time) # ensure that exposure_time
# column comes after sample_time column


# Format previously exposed cohort data as needed for modelling
prev_exp <- prev_exp %>%
  select(study_idn, t_d, antigen, MFI) %>% # select relevant columns
  mutate_at("MFI", as.numeric) %>%
  pivot_wider(id_cols = c("study_idn", "t_d"), # pivot the dataset to become wider
              names_from = antigen,
              values_from = MFI) %>%
  arrange(study_idn, t_d) %>%
  mutate(exposure_time = 0) %>% # add exposure time (we assume that exposure
  # occurs at study enrolment at t = 0)
  group_by(study_idn) %>%
  mutate(exposure_time = replace(exposure_time, duplicated(exposure_time), NA)) %>%
  rename(c("ID" = "study_idn",
           "sample_time" = "t_d")) %>% # rename columns appropriately
  relocate(exposure_time, .after = sample_time) # ensure that exposure_time
# column comes after sample_time column


head(prim_inf)

## -----------------------------------------------------------------------------
set.seed(4568)

prim_inf_TSI_data <- prim_inf %>%
  group_by(ID) %>% 
  filter(sample_time > 14) %>%
  filter(n() >= 2) %>% 
  slice_sample(n = 2) %>%
  select(-exposure_time)

prev_exp_TSI_data <- prev_exp %>%
  group_by(ID) %>% 
  filter(sample_time > 14) %>%
  filter(n() >= 2) %>% 
  slice_sample(n = 2) %>%
  select(-exposure_time)

head(prim_inf_TSI_data)

## -----------------------------------------------------------------------------
selected_antigens <- c("PFSEA1", "PTEX150", "MSP1_19", "MSP10", "ASP", "MSRP4", "AMA1", "PF10_0166")
no_antigens <- length(selected_antigens)

## -----------------------------------------------------------------------------
chosen_priors <- list()

for (i in 1:no_antigens) {
  chosen_priors[[paste0("A", i, "_A0_mean")]] <- neg_controls %>%
    filter(antigen == selected_antigens[i]) %>%
    pull(MFI) %>%
    mean()
}

## -----------------------------------------------------------------------------
idx <- 1 # select individual

selected_id <- unique(prim_inf_TSI_data$ID)[idx] # select individual to estimate TSI for

filtered_LD <- prim_inf %>%
  filter(ID != selected_id) # remove that individual from the longitudinal data
# used to inform antibody kinetics

filtered_TSI_data <- prim_inf_TSI_data %>%
  filter(ID == selected_id) # filter TSI data to only have samples for chosen individual

stan_data <- prepare_stan_data_TSI(filtered_LD, selected_antigens, no_antigens, chosen_priors, filtered_TSI_data)

## -----------------------------------------------------------------------------
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_chains <- 4
n_cores <- n_chains
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

## ----eval = FALSE-------------------------------------------------------------
# stan_fit <- rstan::stan(file = here(paste0("case_studies/falciparum_data/est_TSI_longitudinal/Pf_TSI_modelling_", no_antigens, "_antigens.stan")),
#                         data = stan_data,
#                         iter = 30000,
#                         warmup = 10000,
#                         control = control_params,
#                         chains = 4,
#                         save_warmup = TRUE,
#                         seed = 246,
#                         init = list(list(alpha = 100),
#                                     list(alpha = 150),
#                                     list(alpha = 200),
#                                     list(alpha = 300)))

## ----echo = FALSE-------------------------------------------------------------
load(here("case_studies/falciparum_data/est_TSI_longitudinal/results/prim_inf_8_antigens_trav_11_fit.rds"))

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

## ----echo = FALSE-------------------------------------------------------------
load(here("case_studies/falciparum_data/est_TSI_longitudinal/results/prim_inf_longitudinal_TSI_estimates.rds"))

prim_inf_longitudinal_TSI_estimates <- prim_inf_longitudinal_TSI_estimates %>% 
  rename("alpha" = "delta") %>% 
  mutate(data = "Pf primary infected")

## -----------------------------------------------------------------------------
head(prim_inf_longitudinal_TSI_estimates)

## ----fig.width=13, fig.height=7, out.width="95%", dpi = 300-------------------
prim_inf_longitudinal_TSI_estimates %>% 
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
prim_inf_longitudinal_TSI_estimates %>% 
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
prim_inf_longitudinal_TSI_estimates %>% 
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
prim_inf_longitudinal_TSI_estimates %>% 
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


