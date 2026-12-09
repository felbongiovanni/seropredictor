# Applying \`seropredictor\` to a \*Plasmodium falciparum\* case study

## Introduction

This vignette demonstrates the application of `seropredictor` to a
publicly available dataset published by [Yman *et al.*
(2022)](https://www.nature.com/articles/s41467-021-27863-8) of adult
travellers infected with *Plasmodium falciparum*. The objective of the
case study is to test the performance of `seropredictor` in recovering
time-since-infection (TSI) based on randomly selecting two sample times
for each individual to treat as “unknown”. Files related to this case
study can be found in
[**case_studies/falciparum_data**](https://github.com/felbongiovanni/seropredictor/tree/main/case_studies/falciparum_data).
First, we must ensure our data is in the correct format.

## Preparing data

### Formatting data appropriately

The dataset downloaded from the [Yman *et al.*
(2022)](https://www.nature.com/articles/s41467-021-27863-8) is in the
long-format.

``` r

falciparum_data <- read_excel(here("case_studies/falciparum_data/data/yman_falciparum_data.xlsx"))

falciparum_data %>%
  select(study_idn, exposure, antigen, t_d, MFI, log_MFI) %>%
  head()
#> # A tibble: 6 × 6
#>   study_idn exposure           antigen   t_d MFI                log_MFI           
#>   <chr>     <chr>              <chr>   <dbl> <chr>              <chr>             
#> 1 trav_2    Previously exposed AARP       41 291.0000000000001  5.673323267171493 
#> 2 trav_2    Previously exposed AMA1       41 56145.95958202235  10.93571          
#> 3 trav_2    Previously exposed ASP        41 17067.088291841334 9.744907226654414 
#> 4 trav_2    Previously exposed CLAG3.2    41 2029.6846337479465 7.615635707133808 
#> 5 trav_2    Previously exposed EBA140     41 1679.5520438814158 7.426282396295617 
#> 6 trav_2    Previously exposed EBA175     41 39946.351161120416 10.595292611882195
```

It also contains three exposure types:

- primary infected (individuals infected with *P. falciparum* for the
  first time)
- previously exposed (individuals that have been infected with *P.
  falciparum* in the past)
- negative controls

We need to separate each of these exposure types. We will use the
negative controls to help inform our prior for pre-existing antibody
levels ($`\mathrm{A}_0`$) and model the primary infected and previously
exposed cohorts separately. Given we need each antigen to have its own
column, we need to convert the data into a wide-format.

First, we separate the different cohorts. For the negative controls, we
don’t mind if individuals only have a single sample. For the primary
infected and previously exposed cohorts, we need individuals to have
more than one sample to get reliable estimates of antibody kinetics and
to test the performance of TSI estimation when using multiple samples.

``` r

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
```

After separating the cohorts, we convert the data for the primary
infected and previously exposed cohorts into the appropriate wide-format
for Stan later.

``` r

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
#> # A tibble: 6 × 114
#> # Groups:   ID [2]
#>   ID      sample_time exposure_time  AARP   AMA1    ASP CLAG3.2 EBA140 EBA175 EBA181 ETRAMP10.2   GAMA  H101   MSP1  MSP10  MSP11 MSP1_19
#>   <chr>         <dbl>         <dbl> <dbl>  <dbl>  <dbl>   <dbl>  <dbl>  <dbl>  <dbl>      <dbl>  <dbl> <dbl>  <dbl>  <dbl>  <dbl>   <dbl>
#> 1 trav_11          23             0 425.  56146. 56146.   2519.   576. 51662.  2887.     11558. 51937. 5357. 53560. 56146. 24915.  46467.
#> 2 trav_11          85            NA   8.5 56146. 18319.   2615.   220. 16635.  1284.      4428. 17586. 5142. 56146. 30830.  8580.  22497.
#> 3 trav_11         184            NA 153   50881.  8627.   1654.   168.  5045.   918.      4019. 13107. 2795. 56146. 17230.  6248.  16346.
#> 4 trav_11         361            NA 342.  22579.  7076.   1914.   173.  3166.  1080.      3273. 10503. 2321. 29660. 15354.  4499.  17390.
#> 5 trav_12           0             0 187    5929.  4809.   1585.   212.  1997.  1028.      1717.  5002. 1768.  2249.  5128.  3203.   9432.
#> 6 trav_12          13            NA 110.  11581. 56146.   2452.   378.  3385.  1097.      2606. 56146. 3317.  5616. 29544. 25409.  56146.
#> # ℹ 97 more variables: MSP1_Block2_3D7_full <dbl>, MSP1_Block2_3D7_repeat <dbl>, MSP1_Block2_K1_flank <dbl>, MSP1_Block2_MAD20_full <dbl>,
#> #   MSP1_Block2_MAD20_repeat <dbl>, MSP1_Block2_PaloAlto_repeat <dbl>, MSP1_Block2_R033 <dbl>, MSP1_Block2_Wellcome_full <dbl>,
#> #   MSP1_Block2_Wellcome_repeat <dbl>, MSP2 <dbl>, MSP2_CH15019DBL2 <dbl>, MSP2_CHO <dbl>, MSP2_DD2 <dbl>, MSP3 <dbl>, MSP3.5 <dbl>, MSP3.6 <dbl>,
#> #   MSP3_3D7 <dbl>, MSP3_K1 <dbl>, MSP4 <dbl>, MSP5 <dbl>, MSP6 <dbl>, MSP7 <dbl>, MSP8 <dbl>, MSP9 <dbl>, MSPDBL2_C_terminal <dbl>,
#> #   MSPDBL2_N_terminal <dbl>, MSPDBL_C_terminal <dbl>, MSPDBL_N_terminal <dbl>, MSRP1 <dbl>, MSRP2 <dbl>, MSRP3 <dbl>, MSRP4 <dbl>, MSRP5 <dbl>,
#> #   MTRAP <dbl>, P12 <dbl>, P34 <dbl>, P38 <dbl>, P41 <dbl>, PF10_0166 <dbl>, PF113 <dbl>, PF13_0125 <dbl>, PF1400044 <dbl>, PF3D7_0206200 <dbl>,
#> #   PF3D7_0525800_IMC1g <dbl>, PF3D7_0606800 <dbl>, PF3D7_0629500_SEG1 <dbl>, PF3D7_0629500_SEG2 <dbl>, PF3D7_0730800_2 <dbl>, PF3D7_0830500 <dbl>, …
```

Note that for our analysis we use the observed **MFI antibody titres**
not **log-transformed MFI**. This is because we will be using a
**lognormal distribution for our likelihood** for the model-predicted
antibody titres.

We then created separate datasets with the randomly selected sample
times for the individuals we estimated TSI for. We ensured that we had
two sample times greater than 14 days for each individual. If an
individual did not have two sample times greater than 14 days, we did
not estimate the TSI for them.

``` r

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
#> # A tibble: 6 × 113
#> # Groups:   ID [3]
#>   ID      sample_time  AARP   AMA1    ASP CLAG3.2 EBA140 EBA175 EBA181 ETRAMP10.2   GAMA  H101   MSP1  MSP10  MSP11 MSP1_19 MSP1_Block2_3D7_full
#>   <chr>         <dbl> <dbl>  <dbl>  <dbl>   <dbl>  <dbl>  <dbl>  <dbl>      <dbl>  <dbl> <dbl>  <dbl>  <dbl>  <dbl>   <dbl>                <dbl>
#> 1 trav_11         184  153  50881.  8627.   1654.  168.   5045.   918.      4019. 13107. 2795. 56146. 17230.  6248.  16346.                1540.
#> 2 trav_11         361  342. 22579.  7076.   1914.  173.   3166.  1080.      3273. 10503. 2321. 29660. 15354.  4499.  17390.                1970.
#> 3 trav_21          91  185.  4624.  5106.   1441.  110.   1164.   789.      1573. 18393. 1600.  5782.  8355.  3402.  29711.                1860.
#> 4 trav_21          32  392   5260.  8931.   1293.  161.   1234.   763.      1250. 54889. 1226.  9406. 24532.  7845.  56146.                1467.
#> 5 trav_28          89  142.  6200. 21830.   2287.  184.   1335.   852.      2019. 56146. 1728.  7166. 56146. 14296.  29265.                1885.
#> 6 trav_28         395  134.  4879.  3427.   1707.   46.0  1212.  1126.      1874.  4050. 1553.  4692.  5843.  5836.  11119.                1485.
#> # ℹ 96 more variables: MSP1_Block2_3D7_repeat <dbl>, MSP1_Block2_K1_flank <dbl>, MSP1_Block2_MAD20_full <dbl>, MSP1_Block2_MAD20_repeat <dbl>,
#> #   MSP1_Block2_PaloAlto_repeat <dbl>, MSP1_Block2_R033 <dbl>, MSP1_Block2_Wellcome_full <dbl>, MSP1_Block2_Wellcome_repeat <dbl>, MSP2 <dbl>,
#> #   MSP2_CH15019DBL2 <dbl>, MSP2_CHO <dbl>, MSP2_DD2 <dbl>, MSP3 <dbl>, MSP3.5 <dbl>, MSP3.6 <dbl>, MSP3_3D7 <dbl>, MSP3_K1 <dbl>, MSP4 <dbl>,
#> #   MSP5 <dbl>, MSP6 <dbl>, MSP7 <dbl>, MSP8 <dbl>, MSP9 <dbl>, MSPDBL2_C_terminal <dbl>, MSPDBL2_N_terminal <dbl>, MSPDBL_C_terminal <dbl>,
#> #   MSPDBL_N_terminal <dbl>, MSRP1 <dbl>, MSRP2 <dbl>, MSRP3 <dbl>, MSRP4 <dbl>, MSRP5 <dbl>, MTRAP <dbl>, P12 <dbl>, P34 <dbl>, P38 <dbl>, P41 <dbl>,
#> #   PF10_0166 <dbl>, PF113 <dbl>, PF13_0125 <dbl>, PF1400044 <dbl>, PF3D7_0206200 <dbl>, PF3D7_0525800_IMC1g <dbl>, PF3D7_0606800 <dbl>,
#> #   PF3D7_0629500_SEG1 <dbl>, PF3D7_0629500_SEG2 <dbl>, PF3D7_0730800_2 <dbl>, PF3D7_0830500 <dbl>, PF3D7_0831400 <dbl>, PF3D7_0925900 <dbl>, …
```

### Preparing data for Stan

For the purposes of illustrating the preparation of data for Stan, we
will move forward focusing on the **primary infected cohort**. We will
also be focusing on the scenario of wanting to **estimate TSI with two
serological samples**. The procedure that follows was applied the exact
same way to the previously exposed cohort.

Our results indicated that the use of the antibody response to the eight
antigens PFSEA1, PTEX150, MSP1_19, MSP10, ASP, MSRP4, AMA1, PF10_0166
led to the best performance in TSI recovery for the primary infected
cohort. We will use those antigens for this case study.

``` r

selected_antigens <- c("PFSEA1", "PTEX150", "MSP1_19", "MSP10", "ASP", "MSRP4", "AMA1", "PF10_0166")
no_antigens <- length(selected_antigens)
```

We use the **negative controls** to guide the choice of prior mean for
$`\mathrm{A}_0`$ for each antigen. Note that, unlike for the [simulated
case
study](https://felbongiovanni.github.io/seropredictor/articles/est-TSI-longitudinal.html),
and the user provided scripts in
[**user_scripts**](https://github.com/felbongiovanni/seropredictor/tree/main/user_scripts),
we do not provide prior information for $`d_L`$ and $`\beta`$ through R
into Stan but set priors directly in Stan for simplicity given the large
number of antigens for this case study.

``` r

chosen_priors <- list()

for (i in 1:no_antigens) {
  chosen_priors[[paste0("A", i, "_A0_mean")]] <- neg_controls %>%
    filter(antigen == selected_antigens[i]) %>%
    pull(MFI) %>%
    mean()
}
```

A key distinction for this case study is that we need to **remove the
individual we estimate TSI for from the longitudinal data used to inform
antibody kinetics**. This is because we need to perform a leave-one-out
approach given we do not have separate datasets for individuals used to
inform antibody kinetics and individuals to estimate TSI for, like we
created for the simulated data. If you think of it in a “train” and
“test” perspective, we cannot “train” (inform antibody kinetics) and
“test” (estimate TSI) with the same individual.

``` r

idx <- 1 # select individual

selected_id <- unique(prim_inf_TSI_data$ID)[idx] # select individual to estimate TSI for

filtered_LD <- prim_inf %>%
  filter(ID != selected_id) # remove that individual from the longitudinal data
# used to inform antibody kinetics

filtered_TSI_data <- prim_inf_TSI_data %>%
  filter(ID == selected_id) # filter TSI data to only have samples for chosen individual

stan_data <- prepare_stan_data_TSI(filtered_LD, selected_antigens, no_antigens, chosen_priors, filtered_TSI_data)
```

## Passing data to Stan and initialising model

The last key things to specify are the number of chains and sampling
parameters for your model run. Multiple chains are usually recommended
to test convergence. By default `adapt_delta = 0.8` and
`max_treedepth = 10` should be sufficient unless there are convergence
issues or divergent transitions. To get a better understanding of this,
please consult [Stan
documentation](https://mc-stan.org/learn-stan/diagnostics-warnings.html).

``` r

rstan_options(auto_write = FALSE, threads_per_chain = 1)
n_chains <- 4
n_cores <- n_chains
options(mc.cores = n_cores)
control_params <- list(adapt_delta = 0.8,
                       max_treedepth = 10)
```

The final step is to pass this data into the appropriate Stan file. Note
that the correct file will automatically be called based on the number
of antigens passed in. Also note that, for this case study we are using
a **lognormal likelihood**. We also set different starting points to
estimate the TSI ($`\alpha`$) in the “init” argument. This is to ensure
that we effectively explore possible TSI estimates and to test model
convergence.

``` r

stan_fit <- rstan::stan(file = here(paste0("case_studies/falciparum_data/est_TSI_longitudinal/Pf_TSI_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = 4,
                        save_warmup = TRUE,
                        seed = 246,
                        init = list(list(alpha = 100),
                                    list(alpha = 150),
                                    list(alpha = 200),
                                    list(alpha = 300)))
```

## Stan code walk-through

For detailed information about the Stan code to get a better
understanding of the model fitting process, please see [guide to
estimating time-since-infection with multiple serological
samples](https://felbongiovanni.github.io/seropredictor/articles/est-TSI-longitudinal.html).
There are only two key changes we make from the code detailed for the
simulated data compared to this case study:

- we use a **lognormal distribution for the likelihood**
- we set priors (except for $`\mathrm{A}_0`$) within the Stan file

Stan files used for this case study are available in the
[**case_studies/falciparum_data/est_TSI_longitudinal**](https://github.com/felbongiovanni/seropredictor/tree/main/case_studies/falciparum_data/est_TSI_longitudinal)
folder.

## Modelling results

First, we check the diagnostics of the model fit to ensure adequate
effective sample size and convergence across the four chains.

``` r

model_diagnostics <- stan_diagnostics(stan_fit)
#> The maximum sampling time (including warmup) for a chain was 9.31 minutes
#> The largest Rhat value was 1 and the smallest ESS was 8905.33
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
#> [1] 184 361

# Mean TSI for each sample:
colMeans(model_posteriors$pred_TSI)
#> [1] 210.45 387.45

# Median TSI for each sample:
matrixStats::colMedians(model_posteriors$pred_TSI)
#> [1] 198.2518 375.2518

# 95% credible interval for each sample:
apply(model_posteriors$pred_TSI, 2, bayestestR::ci)
#> [[1]]
#> 95% ETI: [72.98, 416.99]
#> 
#> [[2]]
#> 95% ETI: [249.98, 593.99]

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
```

![](falciparum_case_study-figures/unnamed-chunk-13-1.png)

## Examining results for entire cohort of primary infected individuals

We completed the modelling process outlined above for the 14 eligible
individuals to estimate TSI for across three different prior scenarios
for the TSI:

- Uniform(14, 730)
- Normal(100, 200) truncated at \[14, 730\]
- Gamma(2, 0.015) truncated at \[14, 730\]

creating a very large data frame that contained each posterior estimate
for $`\alpha`$ for each individual across the different prior analyses.

``` r

head(prim_inf_longitudinal_TSI_estimates)
#> # A tibble: 6 × 5
#> # Groups:   ID, analysis, data [1]
#>   alpha ID      analysis            data                sample_time
#>   <dbl> <chr>   <chr>               <chr>                     <int>
#> 1  269. trav_11 Uninformative prior Pf primary infected         184
#> 2  446. trav_11 Uninformative prior Pf primary infected         361
#> 3  283. trav_11 Uninformative prior Pf primary infected         184
#> 4  460. trav_11 Uninformative prior Pf primary infected         361
#> 5  341. trav_11 Uninformative prior Pf primary infected         184
#> 6  518. trav_11 Uninformative prior Pf primary infected         361
```

### Accuracy in estimating TSI

We can then assess, across the cohort of individuals, how close the
median estimated TSI is to the true TSI. As we can see, the use of the
gamma prior leads to improved accuracy in recovering TSI compared to the
use of the uninformative prior.

``` r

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
```

![](falciparum_case_study-figures/unnamed-chunk-16-1.png)

We can also calculate the continuous ranked probability score (CRPS) and
the bias to better understand the performance of `seropredictor` in
recovering TSI. These metrics indicate that error in the recovery of TSI
reduces with the use of the gamma prior compared to the uninformative
prior. However, there is higher bias in TSI estimates with the use of
the gamma prior.

``` r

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
#> # A tibble: 6 × 3
#>   TSI_class    analysis             crps
#>   <fct>        <chr>               <dbl>
#> 1 < 12 months  Gamma prior          16.2
#> 2 < 12 months  Normal prior         17.8
#> 3 < 12 months  Uninformative prior  19.9
#> 4 >= 12 months Gamma prior          28.3
#> 5 >= 12 months Normal prior         34.7
#> 6 >= 12 months Uninformative prior  37.5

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
#> # A tibble: 6 × 3
#>   TSI_class    analysis                bias
#>   <fct>        <chr>                  <dbl>
#> 1 < 12 months  Gamma prior         -0.0456 
#> 2 < 12 months  Normal prior        -0.0156 
#> 3 < 12 months  Uninformative prior  0.00920
#> 4 >= 12 months Uninformative prior  0.369  
#> 5 >= 12 months Normal prior         0.370  
#> 6 >= 12 months Gamma prior          0.426
```

### Relationship between TSI and uncertainty

We can also see that there is a relationship with uncertainty in TSI
estimates increasing as the median estimated TSI increases.

``` r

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
```

![](falciparum_case_study-figures/unnamed-chunk-18-1.png)
