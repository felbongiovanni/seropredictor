library(seropredictor)
install_packages()
set.seed(1234)


# Load in raw data
typhoid_data <- read.csv(here("case_studies/typhoid_data/data/TypoidCaseData_github_09.30.21.csv"))


# Filter for Typhi samples
TSI_data <- typhoid_data %>%
  group_by(index_id) %>%
  filter(bldculres == "typhi") %>%
  mutate(age_range = case_when(age < 5 ~ "< 5 yo",
                               age >= 5 & age <= 15 ~ "5-15 yo",
                               age > 15 ~ "> 15 yo"))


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

set.seed(1234)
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


# Save TSI data
save(TSI_data_5_yo, file = here("case_studies/typhoid_data/est_TSI_cross_sec/data/TSI_data_Bangladesh_5_yo.rds"))
save(TSI_data_5_15_yo, file = here("case_studies/typhoid_data/est_TSI_cross_sec/data/TSI_data_Bangladesh_5_15_yo.rds"))











