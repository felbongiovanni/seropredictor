## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----setup, include = FALSE---------------------------------------------------
devtools::document()
library(seropredictor)
install_packages()

## ----include = FALSE----------------------------------------------------------
load(here("case_studies/simulated_data/data/longitudinal_data.rds"))

## -----------------------------------------------------------------------------
head(longitudinal_data, n = 20)

## ----include = FALSE----------------------------------------------------------
load(here("case_studies/simulated_data/data/TSI_data.rds"))
colnames(TSI_data)[3:7] <- c("antigen_1", "antigen_2", "antigen_3", "antigen_4", "antigen_5")

## -----------------------------------------------------------------------------
head(TSI_data, n = 10)

## -----------------------------------------------------------------------------
selected_antigens <- c("antigen_2", "antigen_5")

## -----------------------------------------------------------------------------
no_antigens <- length(selected_antigens)

## -----------------------------------------------------------------------------
# Initialise empty list for population-level parameters for the number of
# antigens specified for modelling
chosen_priors <- setNames(vector("list", no_antigens*6),
                          c(paste0("A", seq_len(no_antigens), "_dl_mean"),
                            paste0("A", seq_len(no_antigens), "_A0_mean"),
                            paste0("A", seq_len(no_antigens), "_beta_mean"),
                            paste0("A", seq_len(no_antigens), "_dl_SD"),
                            paste0("A", seq_len(no_antigens), "_A0_SD"),
                            paste0("A", seq_len(no_antigens), "_beta_SD")))

# Choose prior values. Note that choice of SD should be on log-scale, given it
# will be the logarithm of scale of the lognormal distribution. The specified
# means will be transformed to the logarithm of location within Stan.
chosen_priors$A1_dl_mean <- 150
chosen_priors$A2_dl_mean <- 150

chosen_priors$A1_dl_SD <- 0.35
chosen_priors$A2_dl_SD <- 0.35

chosen_priors$A1_A0_mean <- 2000
chosen_priors$A2_A0_mean <- 2000

chosen_priors$A1_A0_SD <- 0.35
chosen_priors$A2_A0_SD <- 0.35

chosen_priors$A1_beta_mean <- 8000
chosen_priors$A2_beta_mean <- 8000

chosen_priors$A1_beta_SD <- 0.25
chosen_priors$A2_beta_SD <- 0.25


## -----------------------------------------------------------------------------
set.seed(55)

selected_id <- sample(unique(TSI_data$ID), 1)

filtered_TSI_data <- TSI_data %>%
  filter(ID == selected_id) 

filtered_TSI_data

## -----------------------------------------------------------------------------
set.seed(55)

selected_id <- sample(unique(TSI_data$ID), 5)

filtered_TSI_data <- TSI_data %>%
  filter(ID %in% selected_id) 

filtered_TSI_data

## -----------------------------------------------------------------------------
stan_data <- prepare_stan_data_TSI(longitudinal_data, selected_antigens, no_antigens, chosen_priors, filtered_TSI_data)

## -----------------------------------------------------------------------------
rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_chains <- 4
n_cores <- n_chains
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)

## ----eval = FALSE-------------------------------------------------------------
# stan_fit <- rstan::stan(file = here(paste0("stan_scripts/est_TSI_longitudinal/gamma_likelihood/TSI_modelling_", no_antigens, "_antigens.stan")),
#                         data = stan_data,
#                         iter = 30000,
#                         warmup = 10000,
#                         control = control_params,
#                         chains = n_chains,
#                         save_warmup = FALSE,
#                         seed = 246,
#                         init = list(list(alpha = as.array(rep(100, stan_data$N_ind_TSI))),
#                                     list(alpha = as.array(rep(150, stan_data$N_ind_TSI))),
#                                     list(alpha = as.array(rep(200, stan_data$N_ind_TSI))),
#                                     list(alpha = as.array(rep(300, stan_data$N_ind_TSI)))))

## ----include = FALSE----------------------------------------------------------
load(here("case_studies/simulated_data/results/antigen_2_antigen_5_longitudinal_TSI_model_fit.rds"))

## -----------------------------------------------------------------------------
model_diagnostics <- stan_diagnostics(stan_fit)

## -----------------------------------------------------------------------------
model_diagnostics$comp_time

## -----------------------------------------------------------------------------
head(model_diagnostics$summary_stats)

## ----fig.width=10, fig.height=7, out.width="90%", dpi = 300-------------------
traceplot(stan_fit, pars = "alpha")

## ----fig.width=12, fig.height=9, out.width="90%", warning=FALSE, dpi = 300----
pairs(stan_fit, pars = c("A1_A0_mu", "A1_beta_mu", "A1_rho_mu", "A1_da_mu", "A1_ds_mu", "A1_dl_mu", "rate"))

## -----------------------------------------------------------------------------
model_posteriors <- rstan::extract(stan_fit)

dim(model_posteriors$A1_A0_mu) # dimensions for a population-level parameter.
# This will be equal to the number of sampling iterations x the number of chains


dim(model_posteriors$A1_A_0) # dimensions for an individual-level parameter.
# This will be equal to (the number of sampling iterations x the number of
# chains) x the number of individuals in the longitudinal cohort

## -----------------------------------------------------------------------------
head(summary(stan_fit)$summary)

## ----message = FALSE----------------------------------------------------------
plot_params <- c("A1_dl_mu", "A2_dl_mu") # these must be written exactly as they are written in the Stan file
save_path <- here("case_studies/simulated_data/results/plots/")
file_name <- "marginal_dist_pop_dl_longitudinal_TSI"
marginal_distributions(model_posteriors, 
                       plot_params, 
                       selected_antigens, 
                       save_path, 
                       file_name)

## ----echo = FALSE, fig.width=12, fig.height=9, out.width="90%", dpi = 300-----
knitr::include_graphics(paste0(save_path, file_name, ".png"))

## -----------------------------------------------------------------------------
mean(model_posteriors$A1_dl_mu) # posterior mean
median(model_posteriors$A1_dl_mu) # posterior median
bayestestR::ci(model_posteriors$A1_dl_mu, 0.95) # 95% credible interval

## ----warning = FALSE, fig.width=8, fig.height=5, out.width="90%", message = FALSE, dpi = 300----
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


