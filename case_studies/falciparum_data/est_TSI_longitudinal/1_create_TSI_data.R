library(seropredictor)
install_packages()
set.seed(987)

# Load in longitudinal data that has been correctly formatted
load(here("case_studies/falciparum_data/data/prim_inf_longitudinal.rds"))
load(here("case_studies/falciparum_data/data/prev_exp_longitudinal.rds"))


# Randomly select two samples (> 14 days) per individual for both cohorts to create data set to use to recover TSI
prim_inf_TSI_data <- prim_inf %>%
  group_by(ID) %>%
  filter(sample_time > 14) %>%
  filter(n() >= 2)
slice_sample(n = 2) %>%
  select(-exposure_time)

prev_exp_TSI_data <- prev_exp %>%
  group_by(ID) %>%
  filter(sample_time > 14) %>%
  filter(n() >= 2) %>%
  slice_sample(n = 2) %>%
  select(-exposure_time)


# Save data
save(prim_inf_TSI_data, file = here("case_studies/falciparum_data/est_TSI_cross_sec/data/prim_inf_TSI_data.rds"))
save(prev_exp_TSI_data, file = here("case_studies/falciparum_data/est_TSI_cross_sec/data/prev_exp_TSI_data.rds"))




