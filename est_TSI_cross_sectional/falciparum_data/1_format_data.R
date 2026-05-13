source(here::here("functions/setup.r"))

# Read in raw data
falciparum_data <- read.csv(here("est_TSI_cross_sectional/falciparum_data/data/yman_falciparum_data.csv"))

# Read in randomly chosen sample times for individuals to test on
load(here("est_TSI_cross_sectional/falciparum_data/data/prim_inf_cross_sec.rds"))
load(here("est_TSI_cross_sectional/falciparum_data/data/prev_exp_cross_sec.rds"))

# Separate different cohorts from data
neg_controls <- falciparum_data %>% filter(exposure == "Neg. control")
falciparum_data <- falciparum_data %>% group_by(study_idn, antigen) %>% filter(n() > 1)
prim_inf <- falciparum_data %>% filter(exposure == "Primary infected")
prev_exp <- falciparum_data %>% filter(exposure == "Previously exposed")


