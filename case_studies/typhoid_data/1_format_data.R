library(seropredictor)
install_packages()
set.seed(1234)


# Load in raw data
typhoid_data <- read.csv(here("case_studies/typhoid_data/data/TypoidCaseData_github_09.30.21.csv"))

# Filter out individuals that do not have a third visit and filter for Typhi blood cultures
typhoid_data <- typhoid_data %>%
  filter(!is.na(TimeInDays_visit3),
         bldculres == "typhi") %>%
  mutate(age_range = case_when(age < 5 ~ "< 5 yo",
                               age >= 5 & age <= 15 ~ "5-15 yo",
                               age > 15 ~ "> 15 yo"))


# Format longitudinal data in the correct structure for seropredictor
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


# Filter out potential reinfections following the same procedure followed in Aiemjoy et al. (2022)
reinf_ids <- longitudinal_data %>%
  group_by(ID) %>%
  arrange(ID, sample_time) %>%
  filter(((HlyE_IgG > 3*lag(HlyE_IgG) & HlyE_IgA > 3*lag(HlyE_IgA)) | (LPS_IgG > 3*lag(LPS_IgG) & LPS_IgA > 3*lag(LPS_IgA)) |
            (HlyE_IgG > 3*lag(HlyE_IgG) & LPS_IgG > 3*lag(LPS_IgG)) | (HlyE_IgA > 3*lag(HlyE_IgA) & LPS_IgA > 3*lag(LPS_IgA))) & sample_time > 100) %>%
  pull(ID) %>%
  unique()

longitudinal_data <- longitudinal_data %>%
  filter(!ID %in% reinf_ids)


# Create cohorts stratified by age and country
longitudinal_data_5_yo <- longitudinal_data %>%
  filter(Country == "Bangladesh",
         age_range == "< 5 yo") %>%
  select(-c(Country, age_range))

longitudinal_data_5_15_yo <- longitudinal_data %>%
  filter(Country == "Bangladesh",
         age_range == "5-15 yo") %>%
  select(-c(Country, age_range))


# Save longitudinal data
save(longitudinal_data_5_yo, file = here("case_studies/typhoid_data/data/longitudinal_data_Bangladesh_5_yo.rds"))
save(longitudinal_data_5_15_yo, file = here("case_studies/typhoid_data/data/longitudinal_data_Bangladesh_5_15_yo.rds"))














