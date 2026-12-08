# Applying \`seropredictor\` to a typhoidal \*Salmonella\* case study

## Introduction

This vignette demonstrates the application of `seropredictor` to a
publicly available dataset published by [Aiemjoy *et al.*
(2022)](https://www.thelancet.com/journals/lanmic/article/PIIS2666-5247(22)00114-8/fulltext)
of children and adolescents infected with typhoidal *Salmonella*. Files
related to this case study can be found in
**case_studies/typhoid_data/**.

## Preparing data

### Formatting data appropriately

The dataset downloaded from the [Aiemjoy *et al.*
(2022)](https://www.thelancet.com/journals/lanmic/article/PIIS2666-5247(22)00114-8/fulltext)
is in a wide-format.

``` r

typhoid_data_raw <- read.csv(here("case_studies/typhoid_data/data/TypoidCaseData_github_09.30.21.csv"))
head(typhoid_data_raw)
#>   index_id  age    Country bldculres Hospitalized reinf_obs HlyE_IgA_visit1 HlyE_IgA_visit2 HlyE_IgA_visit3
#> 1   indx01  3.1 Bangladesh     typhi          Yes        NA       68.513514        9.540230              NA
#> 2   indx02  7.5 Bangladesh     typhi          Yes        NA       14.131274        5.019011              NA
#> 3   indx03  7.4 Bangladesh     typhi          Yes        NA       88.725869        7.870722              NA
#> 4   indx04 11.2 Bangladesh     typhi           No        NA        3.243243        6.149425              NA
#> 5   indx05  5.0 Bangladesh     typhi           No        NA        5.386100        6.379310              NA
#> 6   indx06 11.5 Bangladesh     typhi           No        NA       18.416988        8.908046              NA
#>   HlyE_IgA_visit4 HlyE_IgA_visit5 HlyE_IgA_visit6 HlyE_IgA_visit7 HlyE_IgG_visit1 HlyE_IgG_visit2 HlyE_IgG_visit3
#> 1              NA              NA              NA              NA      106.290984        28.06324              NA
#> 2              NA              NA              NA              NA        6.393443        20.34653              NA
#> 3              NA              NA              NA              NA      272.827869        99.43069              NA
#> 4              NA              NA              NA              NA       14.938525        30.79051              NA
#> 5              NA              NA              NA              NA       42.295082        28.89328              NA
#> 6              NA              NA              NA              NA       73.217213        60.90909              NA
#>   HlyE_IgG_visit4 HlyE_IgG_visit5 HlyE_IgG_visit6 HlyE_IgG_visit7 LPS_IgA_visit1 LPS_IgA_visit2 LPS_IgA_visit3
#> 1              NA              NA              NA              NA     310.728155      2.0400000             NA
#> 2              NA              NA              NA              NA      31.699029      0.2380952             NA
#> 3              NA              NA              NA              NA     109.757282      8.6904762             NA
#> 4              NA              NA              NA              NA      58.786408     13.3200000             NA
#> 5              NA              NA              NA              NA       2.281553      3.1200000             NA
#> 6              NA              NA              NA              NA      79.466019     10.4400000             NA
#>   LPS_IgA_visit4 LPS_IgA_visit5 LPS_IgA_visit6 LPS_IgA_visit7 LPS_IgG_visit1 LPS_IgG_visit2 LPS_IgG_visit3
#> 1             NA             NA             NA             NA      228.08411       9.035088             NA
#> 2             NA             NA             NA             NA       44.20561       2.030075             NA
#> 3             NA             NA             NA             NA      348.50467      26.503759             NA
#> 4             NA             NA             NA             NA      114.53271      28.421053             NA
#> 5             NA             NA             NA             NA       30.00000      33.830409             NA
#> 6             NA             NA             NA             NA       98.41121      21.140351             NA
#>   LPS_IgG_visit4 LPS_IgG_visit5 LPS_IgG_visit6 LPS_IgG_visit7 MP_IgA_visit1 MP_IgA_visit2 MP_IgA_visit3 MP_IgA_visit4
#> 1             NA             NA             NA             NA            NA            NA            NA            NA
#> 2             NA             NA             NA             NA            NA            NA            NA            NA
#> 3             NA             NA             NA             NA            NA            NA            NA            NA
#> 4             NA             NA             NA             NA            NA            NA            NA            NA
#> 5             NA             NA             NA             NA            NA            NA            NA            NA
#> 6             NA             NA             NA             NA            NA            NA            NA            NA
#>   MP_IgA_visit5 MP_IgA_visit6 MP_IgA_visit7 MP_IgG_visit1 MP_IgG_visit2 MP_IgG_visit3 MP_IgG_visit4 MP_IgG_visit5
#> 1            NA            NA            NA            NA            NA            NA            NA            NA
#> 2            NA            NA            NA            NA            NA            NA            NA            NA
#> 3            NA            NA            NA            NA            NA            NA            NA            NA
#> 4            NA            NA            NA            NA            NA            NA            NA            NA
#> 5            NA            NA            NA            NA            NA            NA            NA            NA
#> 6            NA            NA            NA            NA            NA            NA            NA            NA
#>   MP_IgG_visit6 MP_IgG_visit7 Vi_IgG_visit1 Vi_IgG_visit2 Vi_IgG_visit3 Vi_IgG_visit4 Vi_IgG_visit5 Vi_IgG_visit6
#> 1            NA            NA            NA            NA            NA            NA            NA            NA
#> 2            NA            NA            NA            NA            NA            NA            NA            NA
#> 3            NA            NA            NA            NA            NA            NA            NA            NA
#> 4            NA            NA            NA            NA            NA            NA            NA            NA
#> 5            NA            NA            NA            NA            NA            NA            NA            NA
#> 6            NA            NA            NA            NA            NA            NA            NA            NA
#>   Vi_IgG_visit7 TimeInDays_visit1 TimeInDays_visit2 TimeInDays_visit3 TimeInDays_visit4 TimeInDays_visit5
#> 1            NA                 4               856                NA                NA                NA
#> 2            NA                 4              1162                NA                NA                NA
#> 3            NA                 5              1119                NA                NA                NA
#> 4            NA                 4              1036                NA                NA                NA
#> 5            NA                 2              1016                NA                NA                NA
#> 6            NA                 3               984                NA                NA                NA
#>   TimeInDays_visit6 TimeInDays_visit7
#> 1                NA                NA
#> 2                NA                NA
#> 3                NA                NA
#> 4                NA                NA
#> 5                NA                NA
#> 6                NA                NA
```

First, we filter out individuals that did not have a third visit, for
Typhi blood cultures, and separate individuals by age group.

``` r

typhoid_data <- typhoid_data_raw %>%
  filter(!is.na(TimeInDays_visit3),
         bldculres == "typhi") %>%
  mutate(age_range = case_when(age < 5 ~ "< 5 yo",
                               age >= 5 & age <= 15 ~ "5-15 yo",
                               age > 15 ~ "> 15 yo"))
```

We then reformat the data into the correct format for `seropredictor` by
renaming columns appropriately and removing unnecessary columns. Most
importantly, we remove any rows if there are no IgG or IgA antibody
titres for the LPS antigen or the HlyE antigen.

``` r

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
```

We follow the same procedure outlined by [Aiemjoy *et al.*
(2022)](https://www.thelancet.com/journals/lanmic/article/PIIS2666-5247(22)00114-8/fulltext)
to filter out individuals suspected of having a reinfection during the
study period. That is, if antibody levels increased 3-fold, an
individual was suspected as having a reinfection and removed.

``` r

reinf_ids <- longitudinal_data %>%
  group_by(ID) %>%
  arrange(ID, sample_time) %>%
  filter(((HlyE_IgG > 3*lag(HlyE_IgG) & HlyE_IgA > 3*lag(HlyE_IgA)) | (LPS_IgG > 3*lag(LPS_IgG) & LPS_IgA > 3*lag(LPS_IgA)) |
            (HlyE_IgG > 3*lag(HlyE_IgG) & LPS_IgG > 3*lag(LPS_IgG)) | (HlyE_IgA > 3*lag(HlyE_IgA) & LPS_IgA > 3*lag(LPS_IgA))) & sample_time > 100) %>%
  pull(ID) %>%
  unique()

longitudinal_data <- longitudinal_data %>%
  filter(!ID %in% reinf_ids)
```

We can then create the two cohorts stratified by age.

``` r

longitudinal_data_5_yo <- longitudinal_data %>%
  filter(Country == "Bangladesh",
         age_range == "< 5 yo") %>%
  select(-c(Country, age_range))

longitudinal_data_5_15_yo <- longitudinal_data %>%
  filter(Country == "Bangladesh",
         age_range == "5-15 yo") %>%
  select(-c(Country, age_range))
```

After creating our longitudinal data that will be needed for informing
antibody kinetics, we can then create data for TSI estimation.

``` r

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
```

### Preparing data for Stan

For the purposes of demonstrating this case study, we will move forward
using the 5–15 year old cohort of individuals and estimate TSI using two
randomly selected samples for each individual.

A key difference between this typhoid case study and the *P. falciparum*
and simulated data case studies is that the typhoid data contains data
for different antibody classes; IgG and IgA. We also have a very limited
number of antigens to work with as there is only HlyE and LPS.
Therefore, we use all the information available (both antibody classes
and antigens) and do not select only certain antigens to use.

We chose our priors for our analysis, keeping in mind that the antibody
titres in this dataset are measured in **optical density** from ELISAs.
And instead of having a generic label such as “A1” (meaning antigen 1)
as we did for the simulated data and *P. falciparum* data, we allocate
prior values to specific antibody classes and antigens to avoid
confusion for this case study.

``` r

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
```

As we did for the [*P. falciparum* case
study](https://felbongiovanni.github.io/seropredictor/articles/falciparum_case_study.md),
we implement a leave-one-out approach for this case study to ensure that
the individual we are estimating TSI is removed from the longitudinal
data used to inform antibody kinetics. We also use a different function
to prepare data for Stan, `prepare_stan_data_typhoid_data_TSI`, which
performs the exact same way as the `prepare_stan_data_TSI` function used
for the simulated and *P. falciparum* data, except this specifically
labels antibody classes and antigens.

``` r

idx <- 1

selected_id <- unique(TSI_data_5_15_yo$ID)[idx]

filtered_TSI_data <- TSI_data_5_15_yo %>%
  filter(ID == selected_id)

filtered_longitudinal_data <- longitudinal_data_5_15_yo %>%
  filter(ID != selected_id)

stan_data <- prepare_stan_data_typhoid_data_TSI(filtered_longitudinal_data, chosen_priors, selected_id, NA, filtered_TSI_data)

head(stan_data)
#> $HlyE_IgG_N
#> [1] 286
#> 
#> $HlyE_IgA_N
#> [1] 293
#> 
#> $LPS_IgG_N
#> [1] 271
#> 
#> $LPS_IgA_N
#> [1] 284
#> 
#> $K
#> [1] 81
#> 
#> $N_tau
#> [1] 81
```

Another important distinction for this case study is that **the number
of samples across the different antigens and antibody classes is not the
same for each individual**. This is due to there being missing
observations for individuals, which was not an issue for the simulated
and *P. falciparum* data.

## Passing data to Stan and initialising model

The last key things to specify are the number of chains and sampling
parameters for your model run. Multiple chains are usually recommended
to test convergence. We increase the value of `adapt_delta` to 0.95 and
`max_treedepth` to 12 for sufficient sampling.

``` r

rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_chains <- 4
n_cores <- n_chains
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.95,
                       max_treedepth = 12)
```

The final step is to pass this data into the appropriate Stan file. Note
that, for this case study, we are using a **lognormal likelihood**. We
also set different starting points to estimate the TSI ($`\alpha`$) in
the “init” argument. This is to ensure that we effectively explore
possible TSI estimates and to test model convergence.

``` r

stan_fit <- rstan::stan(file = here("case_studies/typhoid_data/est_TSI_longitudinal/est_TSI_2_antigens_2_Ig_longitudinal.stan"),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 456,
                        init = list(list(delta = 100),
                                    list(delta = 150),
                                    list(delta = 200),
                                    list(delta = 300)))
```

## Stan code walk-through

For detailed information about the Stan code to get a better
understanding of the model fitting process, please see [Guide to
estimating time-since-infection with multiple serological
samples](https://felbongiovanni.github.io/seropredictor/articles/est-TSI-longitudinal.md).
We will only point out significant differences below, therefore, not all
code blocks will be described.

As aforementioned, a significant difference for the typhoid data
compared to the simulated or *P. falciparum* data is that there is not
an equal number of samples across the antibody classes and antigens for
each individual. Given this, we need to handle the data differently.
First, we need to specify varying lengths of vectors for the antibody
titres and corresponding sample times for each antibody class and
antigen.

### Data block

``` stan
data {
  int<lower=0> HlyE_IgG_N; // number of total data points for IgG antibody 
  // titres to HlyE antigen
  
  int<lower=0> HlyE_IgA_N; // number of total data points for IgA antibody
  // titres to HlyE antigen
  
  int<lower=0> LPS_IgG_N; // number of total data points for IgG antibody
  // titres to LPS antigen
  
  int<lower=0> LPS_IgA_N; // number of total data points for IgA antibody 
  // titres to LPS antigen
  
  int<lower=0> K; // total number of individuals
  
  int<lower=0> N_tau; // total number of exposures. Although the number of 
  // samples changes for individuals, the number of exposures does not
  
  vector<lower=0>[HlyE_IgG_N] HlyE_IgG_y; // antibody data for IgG titres to HlyE
  
  vector<lower=0>[HlyE_IgA_N] HlyE_IgA_y; // antibody data for IgA titres to HlyE
  
  vector<lower=0>[LPS_IgG_N] LPS_IgG_y; // antibody data for IgG titres to LPS
  
  vector<lower=0>[LPS_IgA_N] LPS_IgA_y; // antibody data for IgA titres to LPS
  
  vector<lower=0>[HlyE_IgG_N] HlyE_IgG_times; // time points for the IgG observations to HlyE
  
  vector<lower=0>[HlyE_IgA_N] HlyE_IgA_times; // time points for the IgA observations to HlyE
  
  vector<lower=0>[LPS_IgG_N] LPS_IgG_times; // time points for the IgG observations to LPS
  
  vector<lower=0>[LPS_IgA_N] LPS_IgA_times; // time points for the IgA observations to LPS
  
  vector<lower=0>[N_tau] taus; // all exposure times
  
  int<lower=0> HlyE_IgG_size_data[K]; // number of IgG antibody titres and time points for each individual to HlyE
  
  int<lower=0> HlyE_IgA_size_data[K]; // number of IgA antibody titres and time points for each individual to HlyE
  
  int<lower=0> LPS_IgG_size_data[K]; // number of IgG antibody titres and time points for each individual to LPS
  
  int<lower=0> LPS_IgA_size_data[K]; // number of IgA antibody titres and time points for each individual to LPS
  
  int<lower=0> size_tau[K]; // number of exposures for each individual
  
  int<lower=0> LLD_size; // number of samples used to estimate TSI
  
  vector<lower=0>[LLD_size] LLD_times; // observed times to use for TSI estimation
  
  vector<lower=0>[LLD_size] HlyE_IgG_LLD_ab; // IgG antibody titres to HlyE used to estimate TSI
  
  vector<lower=0>[LLD_size] HlyE_IgA_LLD_ab; // IgA antibody titres to HlyE used to estimate TSI
  
  vector<lower=0>[LLD_size] LPS_IgG_LLD_ab; // IgG antibody titres to LPS used to estimate TSI
  
  vector<lower=0>[LLD_size] LPS_IgA_LLD_ab; // IgA antibody titres to LPS used to estimate TSI

  # prior information
  real HlyE_IgG_dl_mean;
  real HlyE_IgG_dl_SD;
  real LPS_IgG_dl_mean;
  real LPS_IgG_dl_SD;
  real HlyE_IgA_dl_mean;
  real HlyE_IgA_dl_SD;
  real LPS_IgA_dl_mean;
  real LPS_IgA_dl_SD;

  real HlyE_IgG_A0_mean;
  real HlyE_IgG_A0_SD;
  real LPS_IgG_A0_mean;
  real LPS_IgG_A0_SD;
  real HlyE_IgA_A0_mean;
  real HlyE_IgA_A0_SD;
  real LPS_IgA_A0_mean;
  real LPS_IgA_A0_SD;

  real HlyE_IgG_beta_mean;
  real HlyE_IgG_beta_SD;
  real LPS_IgG_beta_mean;
  real LPS_IgG_beta_SD;
  real HlyE_IgA_beta_mean;
  real HlyE_IgA_beta_SD;
  real LPS_IgA_beta_mean;
  real LPS_IgA_beta_SD;
}
```

### Model block

Another key difference, in the model block, is that we need to specify a
different half-life of the IgA antibodies to the IgG antibodies. For the
simulated data and *P. falciparum* cases studies we only deal with IgG
antibodies. The other change is that we need separate loops to calculate
the model-predicted antibody titres for each antibody class/antigen
given there is a differing length of observations between them.

``` stan
model {
  // hyperpriors for IgG antibody titres to HlyE
  HlyE_IgG_rho_mu ~ beta(8, 2);
  HlyE_IgG_dl_mu ~ lognormal(lognormal_mu(HlyE_IgG_dl_mean, HlyE_IgG_dl_SD), HlyE_IgG_dl_SD);
  HlyE_IgG_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  HlyE_IgG_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  HlyE_IgG_beta_mu ~ lognormal(lognormal_mu(HlyE_IgG_beta_mean, HlyE_IgG_beta_SD), HlyE_IgG_beta_SD);
  HlyE_IgG_A0_mu ~ lognormal(lognormal_mu(HlyE_IgG_A0_mean, HlyE_IgG_A0_SD), HlyE_IgG_A0_SD);

  HlyE_IgG_rho_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_dl_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_da_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_ds_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_beta_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_A0_sd ~ lognormal(-0.5, 0.5);

  // hyperpriors for IgG antibody titres to LPS
  LPS_IgG_rho_mu ~ beta(8, 2);
  LPS_IgG_dl_mu ~ lognormal(lognormal_mu(LPS_IgG_dl_mean, LPS_IgG_dl_SD), LPS_IgG_dl_SD);
  LPS_IgG_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  LPS_IgG_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  LPS_IgG_beta_mu ~ lognormal(lognormal_mu(LPS_IgG_beta_mean, LPS_IgG_beta_SD), LPS_IgG_beta_SD);
  LPS_IgG_A0_mu ~ lognormal(lognormal_mu(LPS_IgG_A0_mean, LPS_IgG_A0_SD), LPS_IgG_A0_SD);

  LPS_IgG_rho_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_dl_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_da_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_ds_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_beta_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_A0_sd ~ lognormal(-0.5, 0.5);

  // hyperpriors for IgA antibody titres to HlyE
  HlyE_IgA_rho_mu ~ beta(8, 2);
  HlyE_IgA_dl_mu ~ lognormal(lognormal_mu(HlyE_IgA_dl_mean, HlyE_IgA_dl_SD), HlyE_IgA_dl_SD);
  HlyE_IgA_da_mu ~ lognormal(lognormal_mu(6, 0.2), 0.2);
  HlyE_IgA_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  HlyE_IgA_beta_mu ~ lognormal(lognormal_mu(HlyE_IgA_beta_mean, HlyE_IgA_beta_SD), HlyE_IgA_beta_SD);
  HlyE_IgA_A0_mu ~ lognormal(lognormal_mu(HlyE_IgA_A0_mean, HlyE_IgA_A0_SD), HlyE_IgA_A0_SD);

  HlyE_IgA_rho_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_dl_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_da_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_ds_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_beta_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_A0_sd ~ lognormal(-0.5, 0.5);

  // hyperpriors for IgA antibody titres to LPS
  LPS_IgA_rho_mu ~ beta(8, 2);
  LPS_IgA_dl_mu ~ lognormal(lognormal_mu(LPS_IgA_dl_mean, LPS_IgA_dl_SD), LPS_IgA_dl_SD);
  LPS_IgA_da_mu ~ lognormal(lognormal_mu(6, 0.2), 0.2);
  LPS_IgA_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  LPS_IgA_beta_mu ~ lognormal(lognormal_mu(LPS_IgA_beta_mean, LPS_IgA_beta_SD), LPS_IgA_beta_SD);
  LPS_IgA_A0_mu ~ lognormal(lognormal_mu(LPS_IgA_A0_mean, LPS_IgA_A0_SD), LPS_IgA_A0_SD);

  LPS_IgA_rho_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_dl_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_da_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_ds_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_beta_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_A0_sd ~ lognormal(-0.5, 0.5);

  // measurement error
  log_sd ~ lognormal(-0.5, 0.5);


  for (i in 1:K) { // loop through each individual
  
    // need to get the observed times for each individual separately for each
    // antibody class/antigen given the different sizes of vectors
    vector[HlyE_IgG_size_data[i]] HlyE_IgG_time_seg = segment(HlyE_IgG_times, sum(HlyE_IgG_size_data[:i-1])+1, HlyE_IgG_size_data[i]);
    vector[HlyE_IgA_size_data[i]] HlyE_IgA_time_seg = segment(HlyE_IgA_times, sum(HlyE_IgA_size_data[:i-1])+1, HlyE_IgA_size_data[i]);
    vector[LPS_IgG_size_data[i]] LPS_IgG_time_seg = segment(LPS_IgG_times, sum(LPS_IgG_size_data[:i-1])+1, LPS_IgG_size_data[i]);
    vector[LPS_IgA_size_data[i]] LPS_IgA_time_seg = segment(LPS_IgA_times, sum(LPS_IgA_size_data[:i-1])+1, LPS_IgA_size_data[i]);

    // calculate the decay of pre-existing antibody levels for each individual
    // separately for each antibody class/antigen
    vector[HlyE_IgG_size_data[i]] HlyE_IgG_pred_ab = HlyE_IgG_A_0[i]*exp(-HlyE_IgG_r_l[i]*HlyE_IgG_time_seg);
    vector[LPS_IgG_size_data[i]] LPS_IgG_pred_ab = LPS_IgG_A_0[i]*exp(-LPS_IgG_r_l[i]*LPS_IgG_time_seg);
    vector[HlyE_IgA_size_data[i]] HlyE_IgA_pred_ab = HlyE_IgA_A_0[i]*exp(-HlyE_IgA_r_l[i]*HlyE_IgA_time_seg);
    vector[LPS_IgA_size_data[i]] LPS_IgA_pred_ab = LPS_IgA_A_0[i]*exp(-LPS_IgA_r_l[i]*LPS_IgA_time_seg);

    for (j in 1:num_elements(HlyE_IgG_time_seg)) { // calculate the
    // model-predicted antibody titres for IgG titres to HlyE
      HlyE_IgG_pred_ab[j] += biphasic_model(HlyE_IgG_r_a[i], HlyE_IgG_r_s[i], HlyE_IgG_r_l[i], HlyE_IgG_A_0[i], HlyE_IgG_beta[i], HlyE_IgG_rho[i], HlyE_IgG_time_seg[j], taus[i]);
    }
    
    for (j in 1:num_elements(HlyE_IgA_time_seg)) { // calculate the
    // model-predicted antibody titres for IgA titres to HlyE
      HlyE_IgA_pred_ab[j] += biphasic_model(HlyE_IgA_r_a[i], HlyE_IgA_r_s[i], HlyE_IgA_r_l[i], HlyE_IgA_A_0[i], HlyE_IgA_beta[i], HlyE_IgA_rho[i], HlyE_IgA_time_seg[j], taus[i]);
    }
    
    for (j in 1:num_elements(LPS_IgG_time_seg)) { // calculate the
    // model-predicted antibody titres for IgG titres to LPS
      LPS_IgG_pred_ab[j] += biphasic_model(LPS_IgG_r_a[i], LPS_IgG_r_s[i], LPS_IgG_r_l[i], LPS_IgG_A_0[i], LPS_IgG_beta[i], LPS_IgG_rho[i], LPS_IgG_time_seg[j], taus[i]);
    }
    
    for (j in 1:num_elements(LPS_IgA_time_seg)) { // calculate the
    // model-predicted antibody titres for IgA titres to LPS
      LPS_IgA_pred_ab[j] += biphasic_model(LPS_IgA_r_a[i], LPS_IgA_r_s[i], LPS_IgA_r_l[i], LPS_IgA_A_0[i], LPS_IgA_beta[i], LPS_IgA_rho[i], LPS_IgA_time_seg[j], taus[i]);
    }
    
    // calculate the likelihood for the model-predicted antibody levels for
    // individual i across both antigens and antibody classes
    segment(HlyE_IgG_y, sum(HlyE_IgG_size_data[:i-1])+1, HlyE_IgG_size_data[i]) ~ lognormal(vlognormal_mu(HlyE_IgG_pred_ab, log_sd), log_sd);
    segment(LPS_IgG_y, sum(LPS_IgG_size_data[:i-1])+1, LPS_IgG_size_data[i]) ~ lognormal(vlognormal_mu(LPS_IgG_pred_ab, log_sd), log_sd);
    segment(HlyE_IgA_y, sum(HlyE_IgA_size_data[:i-1])+1, HlyE_IgA_size_data[i]) ~ lognormal(vlognormal_mu(HlyE_IgA_pred_ab, log_sd), log_sd);
    segment(LPS_IgA_y, sum(LPS_IgA_size_data[:i-1])+1, LPS_IgA_size_data[i]) ~ lognormal(vlognormal_mu(LPS_IgA_pred_ab, log_sd), log_sd);
  }
  
  // create vector for model-predicted antibody titres for TSI estimation
  vector[LLD_size] HlyE_IgG_pred_LLD;
  vector[LLD_size] HlyE_IgA_pred_LLD;
  vector[LLD_size] LPS_IgG_pred_LLD;
  vector[LLD_size] LPS_IgA_pred_LLD;

  // for each observed sample time we are using to estimate TSI, calculate the
  // model-predicted antibody titre
  for (n in 1:LLD_size) {
    HlyE_IgG_pred_LLD[n] = biphasic_model_TSI(HlyE_IgG_r_a_TSI, HlyE_IgG_r_s_TSI, HlyE_IgG_r_l_TSI, HlyE_IgG_A_0_TSI, HlyE_IgG_beta_TSI, HlyE_IgG_rho_TSI, alpha, LLD_times[n]);
    
    HlyE_IgA_pred_LLD[n] = biphasic_model_TSI(HlyE_IgA_r_a_TSI, HlyE_IgA_r_s_TSI, HlyE_IgA_r_l_TSI, HlyE_IgA_A_0_TSI, HlyE_IgA_beta_TSI, HlyE_IgA_rho_TSI, alpha, LLD_times[n]);
    
    LPS_IgG_pred_LLD[n] = biphasic_model_TSI(LPS_IgG_r_a_TSI, LPS_IgG_r_s_TSI, LPS_IgG_r_l_TSI, LPS_IgG_A_0_TSI, LPS_IgG_beta_TSI, LPS_IgG_rho_TSI, alpha, LLD_times[n]);
    
    LPS_IgA_pred_LLD[n] = biphasic_model_TSI(LPS_IgA_r_a_TSI, LPS_IgA_r_s_TSI, LPS_IgA_r_l_TSI, LPS_IgA_A_0_TSI, LPS_IgA_beta_TSI, LPS_IgA_rho_TSI, alpha, LLD_times[n]);
  }
  
  // calculate the likelihood across both antigens and antibody classes
  HlyE_IgG_LLD_ab ~ lognormal(vlognormal_mu(HlyE_IgG_pred_LLD, log_sd), log_sd);
  HlyE_IgA_LLD_ab ~ lognormal(vlognormal_mu(HlyE_IgA_pred_LLD, log_sd), log_sd);
  LPS_IgG_LLD_ab ~ lognormal(vlognormal_mu(LPS_IgG_pred_LLD, log_sd), log_sd);
  LPS_IgA_LLD_ab ~ lognormal(vlognormal_mu(LPS_IgA_pred_LLD, log_sd), log_sd);
}
```

## Modelling results

First, we check the diagnostics of the model fit to ensure adequate
effective sample size and convergence across the four chains.

``` r

model_diagnostics <- stan_diagnostics(stan_fit)
#> The maximum sampling time (including warmup) for a chain was 26.54 minutes
#> The largest Rhat value was 1 and the smallest ESS was 1374.48
```

After checking diagnostics, we can examine how accurately
`seropredictor` recovered the TSI for the two sample times for the
selected individual. As we can see, the median posterior estimate for
each sample is quite close to the true TSI and the true TSI is within
the 95% credible intervals.

``` r

model_posteriors <- rstan::extract(stan_fit)

# True TSI:
filtered_TSI_data$sample_time
#> [1]  30 188

# Mean TSI for each sample:
colMeans(model_posteriors$pred_TSI)
#> [1]  79.34319 237.34319

# Median TSI for each sample:
matrixStats::colMedians(model_posteriors$pred_TSI)
#> [1]  52.60803 210.60803

# 95% credible interval for each sample: 
apply(model_posteriors$pred_TSI, 2, bayestestR::ci)
#> [[1]]
#> 95% ETI: [15.98, 287.66]
#> 
#> [[2]]
#> 95% ETI: [173.98, 445.66]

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
```

![plot of chunk
unnamed-chunk-17](typhoid_case_study-figures/unnamed-chunk-17-1.png)

plot of chunk unnamed-chunk-17

## Examining results for entire cohort of primary infected individuals

We completed the modelling process outlined above for the 67 eligible
individuals to estimate TSI for across three different prior scenarios
for the TSI:

- Uniform(14, 730)
- Normal(100, 200) truncated at \[14, 730\]
- Gamma(2, 0.015) truncated at \[14, 730\]

creating a very large data frame that contained each posterior estimate
for $`\alpha`$ for each individual across the different prior analyses.

``` r

head(typhoid_longitudinal_TSI_estimates)
#> # A tibble: 6 × 5
#> # Groups:   ID [1]
#>   alpha ID      analysis     data                sample_time
#>   <dbl> <chr>   <chr>        <chr>                     <int>
#> 1  116. indx107 Normal prior Typhoid (5-15 y.o.)          94
#> 2  210. indx107 Normal prior Typhoid (5-15 y.o.)         188
#> 3  131. indx107 Normal prior Typhoid (5-15 y.o.)          94
#> 4  225. indx107 Normal prior Typhoid (5-15 y.o.)         188
#> 5  234. indx107 Normal prior Typhoid (5-15 y.o.)          94
#> 6  328. indx107 Normal prior Typhoid (5-15 y.o.)         188
```

### Accuracy in estimating TSI

We can then assess, across the cohort of individuals, how close the
median estimated TSI is to the true TSI. As we can see, the use of the
gamma prior leads to improved accuracy in recovering TSI compared to the
use of the uninformative prior.

``` r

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
```

![plot of chunk
unnamed-chunk-20](typhoid_case_study-figures/unnamed-chunk-20-1.png)

plot of chunk unnamed-chunk-20

We can also calculate the continuous ranked probability score (CRPS) and
the bias to better understand the performance of `seropredictor` in
recovering TSI. These metrics indicate that error and bias in the
recovery of TSI reduces with the use of the gamma prior compared to the
uninformative prior.

``` r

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
#> # A tibble: 6 × 3
#>   TSI_class    analysis             crps
#>   <fct>        <chr>               <dbl>
#> 1 >= 12 months Gamma prior          25.6
#> 2 < 12 months  Gamma prior          28.8
#> 3 >= 12 months Normal prior         36.0
#> 4 < 12 months  Normal prior         42.2
#> 5 >= 12 months Uninformative prior  49.1
#> 6 < 12 months  Uninformative prior  59.7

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
#> # A tibble: 6 × 3
#>   TSI_class    analysis             bias
#>   <fct>        <chr>               <dbl>
#> 1 < 12 months  Gamma prior         0.248
#> 2 < 12 months  Normal prior        0.274
#> 3 < 12 months  Uninformative prior 0.303
#> 4 >= 12 months Gamma prior         0.365
#> 5 >= 12 months Normal prior        0.385
#> 6 >= 12 months Uninformative prior 0.417
```

### Relationship between TSI and uncertainty

We can also see that there is a relationship with uncertainty in TSI
estimates increasing as the median estimated TSI increases.

``` r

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
```

![plot of chunk
unnamed-chunk-22](typhoid_case_study-figures/unnamed-chunk-22-1.png)

plot of chunk unnamed-chunk-22
