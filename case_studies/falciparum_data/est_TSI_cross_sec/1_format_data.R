library(seropredictor)
install_packages()


# Read in raw data
falciparum_data <- read_excel("est_TSI_cross_sectional/falciparum_data/data/yman_falciparum_data.xlsx")

# Separate different cohorts from data
neg_controls <- falciparum_data %>%
  filter(exposure == "Neg. control")
falciparum_data <- falciparum_data %>%
  group_by(study_idn, antigen) %>%
  filter(n() > 1)
prim_inf <- falciparum_data %>%
  filter(exposure == "Primary infected")
prev_exp <- falciparum_data %>%
  filter(exposure == "Previously exposed")

# Remove unnecessary columns from negative controls
neg_controls <- neg_controls %>%
  select(antigen, MFI) %>%
  mutate_at("MFI", as.numeric)

# Format primary infected cohort data as needed for modelling
prim_inf <- prim_inf %>%
  select(study_idn, t_d, antigen, MFI) %>%
  mutate_at("MFI", as.numeric) %>%
  pivot_wider(id_cols = c("study_idn", "t_d"),
              names_from = antigen,
              values_from = MFI) %>%
  arrange(study_idn, t_d) %>%
  mutate(exposure_time = 0) %>%
  group_by(study_idn) %>%
  mutate(exposure_time = replace(exposure_time, duplicated(exposure_time), NA)) %>%
  rename(c("ID" = "study_idn",
           "sample_time" = "t_d")) %>%
  relocate(exposure_time, .after = sample_time)

# Format previously exposed cohort data as needed for modelling
prev_exp <- prev_exp %>%
  select(study_idn, t_d, antigen, MFI) %>%
  mutate_at("MFI", as.numeric) %>%
  pivot_wider(id_cols = c("study_idn", "t_d"),
              names_from = antigen,
              values_from = MFI) %>%
  arrange(study_idn, t_d) %>%
  mutate(exposure_time = 0) %>%
  group_by(study_idn) %>%
  mutate(exposure_time = replace(exposure_time, duplicated(exposure_time), NA)) %>%
  rename(c("ID" = "study_idn",
           "sample_time" = "t_d")) %>%
  relocate(exposure_time, .after = sample_time)

# Save longitudinal data
save(prim_inf, file = here("est_TSI_cross_sectional/falciparum_data/data/prim_inf_longitudinal.rds"))
save(prev_exp, file = here("est_TSI_cross_sectional/falciparum_data/data/prev_exp_longitudinal.rds"))
save(neg_controls, file = here("est_TSI_cross_sectional/falciparum_data/data/neg_controls.rds"))

