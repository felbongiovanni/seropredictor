# Guide to estimating time-since-infection with multiple serological samples

## Introduction

The purpose of this vignette is to provide an overview of the process of
**estimating time-since-infection** (TSI) using **multiple serological
samples** for each individual. We will provide a guide to the expected
format of the data required to pass into Stan and a walk through of the
Stan code. This guide will walk-through the general outline of the
scripts provided in the **stan_scripts/est_TSI_longitudinal/** folder,
which are used for the case study of the simulated data. If you do not
wish to estimate TSI and only want to conduct antibody kinetics
modelling, please see the [Guide to modelling antibody
kinetics](https://felbongiovanni.github.io/seropredictor/articles/modelling-kinetics.md).

## Preparing data for modelling

An example is shown below of the expected format of the longitudinal
serological data for the modelling of antibody kinetics, as discussed in
the [Quick start guide to
seropredictor](https://felbongiovanni.github.io/seropredictor/articles/getting-started.md)
vignette.

``` r

head(longitudinal_data, n = 20)
#> # A tibble: 20 × 8
#> # Groups:   ID [3]
#>       ID sample_time exposure_time antigen_1 antigen_2 antigen_3 antigen_4 antigen_5
#>    <int>       <dbl>         <dbl>     <dbl>     <dbl>     <dbl>     <dbl>     <dbl>
#>  1     1           0             0     5108.     2962.     3462.     4472.     2502.
#>  2     1          26            NA     5894.    19669.    24555.    13280.    16254.
#>  3     1          51            NA     5099.    21262.    23609.    12874.    17221.
#>  4     1          77            NA     3242.    18420.    24031.    11101.    12417.
#>  5     1         103            NA     3420.    17438.    25159.    10360.    12444.
#>  6     1         128            NA     4292.    14364.    23300.    11420.    11806.
#>  7     1         154            NA     2710.    14789.    21006.    10682.     7572.
#>  8     1         179            NA     3315.    13324.    19107.     8437.     5939.
#>  9     1         205            NA     3376.    12980.    18293.    10372.     6357.
#> 10     1         231            NA     3527.    11034.    16319.     8162.     5924.
#> 11     1         256            NA     2786.    10494.    17507.     8394.     4114.
#> 12     1         282            NA     3227.    11004.    14131.     6659.     4475.
#> 13     2           0             0     3456.     3052.     5029.     3966.     2261.
#> 14     2          65            NA    10229.    23914.    53270.     4430.     6906.
#> 15     2         130            NA     9905.    12844.    49952.     4092.     5494.
#> 16     2         196            NA     7230.     7767.    44213.     2142.     4082.
#> 17     2         261            NA     6164.     5416.    40393.     2549.     3694.
#> 18     2         326            NA     4109.     3016.    40017.     2699.     4221.
#> 19     2         391            NA     4158.     1498.    36362.     1230.     3048.
#> 20     3           0             0     3299.     3579.     1803.     4372.     3796.
```

In addition to this, antibody titres are required of the individual/s
you wish to estimate the TSI for. This dataset should not contain an
“exposure_time” column, but must contain a “sample_time” column. The
sample time column MUST be filled with the time of sample collection
relative to the first sample (which will be t = 0).

``` r

head(TSI_data, n = 10)
#> # A tibble: 10 × 7
#>       ID sample_time antigen_1 antigen_2 antigen_3 antigen_4 antigen_5
#>    <int>       <dbl>     <dbl>     <dbl>     <dbl>     <dbl>     <dbl>
#>  1     1         369     4256.     4385.    21957.    10012.     6043.
#>  2     1         184     7417.    13119.    38641.    16139.     9901.
#>  3     2         142     5645.    47815.    14234.    24845.    14603.
#>  4     2          71     5811.    53409.    21692.    29342.    23571.
#>  5     3         411     2819.    12860.    27247.    10149.      938.
#>  6     3         308     3694.    15717.    33779.    10433.     1553.
#>  7     4         249     3710.    23938.    30214.    12113.     5565.
#>  8     4         166     5469.    34307.    45295.    13783.     8981.
#>  9     5         477    17958.     2442.    10415.     2507.     3139.
#> 10     5         409    19171.     4523.     9439.     2995.     4968.
```

Along with the longitudinal and TSI data, there are three arguments that
must be passed to the `prepare_stan_data_TSI` function to gather all
information required for the estimation of antibody kinetics and TSI:

1.  **The selected antigens to model the antibody response to**. You do
    not need to filter out antigens you do not wish to model from your
    longitudinal data, you just need to specify them and ensure they
    match the column names.

``` r

selected_antigens <- c("antigen_2", "antigen_5")
```

2.  **The number of antigens to model the antibody response to**. This
    will be informed by the number of antigens selected.

``` r

no_antigens <- length(selected_antigens)
```

3.  **The population-level priors for $`\mathrm{A_0}`$, $`\beta`$, and
    $`d_L`$**.

``` r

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
```

After confirming all data is in the correct format and selected antigens
and priors have been provided, information can go into the appropriate
function to create a list to read into Stan. It is very important here
to format the TSI data for the exact individuals and samples you wish to
estimate the TSI for. For example, if you wanted to estimate TSI for
only one individual, you would need to filter the TSI for only that
individual:

``` r

set.seed(55)

selected_id <- sample(unique(TSI_data$ID), 1)

filtered_TSI_data <- TSI_data %>%
  filter(ID == selected_id) 

filtered_TSI_data
#> # A tibble: 2 × 7
#>      ID sample_time antigen_1 antigen_2 antigen_3 antigen_4 antigen_5
#>   <int>       <dbl>     <dbl>     <dbl>     <dbl>     <dbl>     <dbl>
#> 1    62         118     4358.    25305.    52307.    44408.     1834.
#> 2    62          59     7298.    33967.    52497.    47888.     3249.
```

Otherwise, if you wish the estimate the TSI for multiple individuals at
once, you must filter the TSI data for only those individuals:

``` r

set.seed(55)

selected_id <- sample(unique(TSI_data$ID), 5)

filtered_TSI_data <- TSI_data %>%
  filter(ID %in% selected_id) 

filtered_TSI_data
#> # A tibble: 10 × 7
#>       ID sample_time antigen_1 antigen_2 antigen_3 antigen_4 antigen_5
#>    <int>       <dbl>     <dbl>     <dbl>     <dbl>     <dbl>     <dbl>
#>  1     1         369     4256.     4385.    21957.    10012.     6043.
#>  2     1         184     7417.    13119.    38641.    16139.     9901.
#>  3    62         118     4358.    25305.    52307.    44408.     1834.
#>  4    62          59     7298.    33967.    52497.    47888.     3249.
#>  5   109         161    16111.    29060.    49233.    20385.     9127.
#>  6   109          32    20125.    43135.    38706.    22683.    20938.
#>  7   163         281     4813.      341.    27162.     7451.    12391.
#>  8   163         168     8532.     1626.    35866.     9239.    26708.
#>  9   172         193    16835.     9142.    41031.    13608.     7201.
#> 10   172         145    14509.    11548.    42356.    17636.    10831.
```

After filtering the TSI data for only the individuals of interest, we
pass the datasets and the choice of priors a function to prepare the
data for Stan.

``` r

stan_data <- prepare_stan_data_TSI(longitudinal_data, selected_antigens, no_antigens, chosen_priors, filtered_TSI_data)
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
of antigens passed in. Also note that, given for this vignette we are
using the simulated data, we are using a **gamma likelihood**. Change
this to suit your modelling needs. We also set different starting points
to estimate the TSI ($`\alpha`$) in the “init” argument, with all
individuals we estimate TSI having the same starting points for each
chain. This is to ensure that we effectively explore possible TSI
estimates and to test model convergence.

``` r

stan_fit <- rstan::stan(file = here(paste0("stan_scripts/est_TSI_longitudinal/gamma_likelihood/TSI_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = n_chains,
                        save_warmup = FALSE,
                        seed = 246,
                        init = list(list(alpha = as.array(rep(100, stan_data$N_ind_TSI))),
                                    list(alpha = as.array(rep(150, stan_data$N_ind_TSI))),
                                    list(alpha = as.array(rep(200, stan_data$N_ind_TSI))),
                                    list(alpha = as.array(rep(300, stan_data$N_ind_TSI)))))
```

## Stan code walk-through

This section will provide a detailed overview of each block in the Stan
code.

### Functions

The first block, `functions`, specifies important functions that are
required for modelling. The first function provided is the bi-phasic
decay model as detailed in the [Quick start guide to
seropredictor](https://felbongiovanni.github.io/seropredictor/articles/getting-started.md).
Descriptions of the other functions are commented below.

``` stan
functions {
  real biphasic_model(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real time, real tau){
    return (time >= tau) * beta * (rho * ((exp(-r_s*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_l)));
  }
  
  // the bi-phasic exponential decay model used for the estimation of TSI. 
  // The key difference between this model and the one above is the removal of
  // the Heaviside function and the addition of the estimated TSI to the 
  // observed sample collection time
  real biphasic_model_TSI(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real alpha, real time){
    return A_0*exp(-r_l*(time + alpha)) + beta * (rho * ((exp(-r_s*(time + alpha))-exp(-r_a*(time + alpha))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time + alpha))-exp(-r_a*(time + alpha))) / (r_a-r_l)));
  }

  // ensures that the model-predicted antibody titre, mean_ab, is equal to the
  // arithmetic mean of the observed antibody titre (from the longitudinal data)
  // given the parameterisation of the gamma distribution. This function handles
  // a vector of model-predicted antibody titres that require transformation.
  vector vgamma_shape(vector mean_ab, real beta) {
    return mean_ab*beta;
  }

  // ensures that the model-predicted antibody titre, mean_ab, is equal to the
  // arithmetic mean of the observed antibody titre (from the longitudinal data)
  // given the parameterisation of the gamma distribution. This function handles
  // a single model-predicted antibody titre that requires transformation.
  real gamma_shape(real mean_ab, real beta) {
    return mean_ab*beta;
  }

  // ensures that the model-predicted antibody titre or prior value on a 
  // natural scale, obs_mean, is equal to the arithmetic mean of that observed
  // antibody titre or prior value given the parameterisation of the lognormal
  // distribution. This function handles a value that requires transformation.
  real lognormal_mu(real obs_mean, real sigma) {
    return log(obs_mean) - pow(sigma, 2)/2;
  }
}
```

### Data

The second block in the Stan code, `data`, passes in all information
that was provided in R, and formatted in the `prepare_stan_data_TSI`
function, to Stan.

``` stan
data {
  int<lower=0> N; // the total number of data points passed in from the 
  // longitudinal data. This should be equal to the number of rows in the
  // longitudinal data
  
  int<lower=0> K; // the total number of unique individuals
  
  int<lower=0> N_tau; // the total number of exposures, summed across all
  // individuals
  
  vector<lower=0>[N] A1_y; // the total observed antibody titres from the 
  // longitudinal data for the first specified antigen. This will also be equal
  // to the number of rows in the longitudinal data
  
  vector<lower=0>[N] A2_y; // the total observed antibody titres from the 
  // longitudinal data for the second specified antigen. This will also be equal
  // to the number of rows in the longitudinal data
  
  vector<lower=0>[N] times; // the total sample times for all individuals in
  // the longitudinal data. This will also be equal to the number of rows in the
  // longitudinal data
  
  vector<lower=0>[N_tau] taus; // the total exposure times for all individuals
  // in the longitudinal data
  
  int<lower=0> size_data[K]; // the total number of antibody and time points
  // (it is assumed that the number of antibody samples = number of sample 
  // times) for each individual
  
  int<lower=0> size_tau[K]; // the number of exposures for each individual
  
  int<lower=0> LLD_N; // number of samples for all individuals to estimate 
  // TSI for
  
  int<lower=0> N_ind_TSI; // number of individuals to estimate TSI for
  
  int<lower=0> LLD_size_data[N_ind_TSI]; // number of sample points per
  // individual
  
  vector<lower=0>[LLD_N] LLD_times; // observed sample collection times for 
  // antibody titres used to estimate TSI
  
  vector<lower=0>[LLD_N] A1_LLD_ab; // antigen 1 antibody titres
  // for the individuals we are estimating TSI for
  
  vector<lower=0>[LLD_N] A2_LLD_ab; // antigen 2 antibody titres
  // for the individuals we are estimating TSI for


  # prior information passed in from R
  real A1_dl_mean;
  real A1_dl_SD;
  real A2_dl_mean;
  real A2_dl_SD;

  real A1_A0_mean;
  real A1_A0_SD;
  real A2_A0_mean;
  real A2_A0_SD;

  real A1_beta_mean;
  real A1_beta_SD;
  real A2_beta_mean;
  real A2_beta_SD;
}
```

### Parameters

The third block, `parameters`, is where we define the parameters we will
be estimating.

``` stan
parameters {
  // individual-level parameters for the first specified antigen
  
  vector<lower=0>[N_tau] A1_beta; // this is the boost of antibodies, it is
  // estimated for each exposure so the number of beta parameters is equal to 
  // the number of exposures in the longitudinal data. If each individual has
  // one exposure, it is equal to the number of individuals
  
  vector<lower=0,upper=1>[K] A1_rho; // this is the proportion of short-lived
  // plasma cells, so it is bounded by [0,1]. There is one parameter for 
  // each individual
  
  vector<lower=1>[K] A1_d_a; // this is the antibody (assumed to be IgG)
  // half-life and has a lower-bound of 1 as we do not want the half-life to 
  // be < 1 day. There is one parameter for each individual
  
  vector<lower=1>[K] A1_d_l; // this is the long-lived plasma cell
  // half-life and has a lower-bound of 1 as we do not want the half-life to 
  // be < 1 day. There is one parameter for each individual
  
  vector<lower=1>[K] A1_d_s; // this is the short-lived plasma cell
  // half-life and has a lower-bound of 1 as we do not want the half-life to 
  // be < 1 day. There is one parameter for each individual
  
  vector<lower=0>[K] A1_A_0; // this is the level of pre-existing antibodies. 
  // There is one parameter for each individual


  // individual-level parameters for the second specified antigen. The 
  // parameter meanings are the same as above, just for a different antigen
  vector<lower=0>[N_tau] A2_beta;
  vector<lower=0,upper=1>[K] A2_rho;
  vector<lower=1>[K] A2_d_a;
  vector<lower=1>[K] A2_d_l;
  vector<lower=1>[K] A2_d_s;
  vector<lower=0>[K] A2_A_0;
  
  
  // individual-level parameters for individuals we are estimating TSI for
  // antigen 1
  vector<lower=0>[N_ind_TSI] A1_beta_TSI;
  vector<lower=0,upper=1>[N_ind_TSI] A1_rho_TSI;
  vector<lower=1>[N_ind_TSI] A1_d_a_TSI;
  vector<lower=1>[N_ind_TSI] A1_d_l_TSI;
  vector<lower=1>[N_ind_TSI] A1_d_s_TSI;
  vector<lower=0>[N_ind_TSI] A1_A_0_TSI;

  // antigen 2
  vector<lower=0>[N_ind_TSI] A2_beta_TSI;
  vector<lower=0,upper=1>[N_ind_TSI] A2_rho_TSI;
  vector<lower=1>[N_ind_TSI] A2_d_a_TSI;
  vector<lower=1>[N_ind_TSI] A2_d_l_TSI;
  vector<lower=1>[N_ind_TSI] A2_d_s_TSI;
  vector<lower=0>[N_ind_TSI] A2_A_0_TSI;

  // parameter for TSI that has a lower-bound of 14 and upper-bound of 730.
  // These bounds are set for identifiability reasons
  vector<lower=14,upper=730>[N_ind_TSI] alpha;


  // population-level parameters to the first specified antigen. The meaning of
  // these parameters is the same as mentioned above at the individual-level, 
  // only estimated for the population-level mean
  real<lower=0> A1_beta_mu;
  real<lower=0,upper=1> A1_rho_mu;
  real<lower=1> A1_da_mu;
  real<lower=1> A1_dl_mu;
  real<lower=1> A1_ds_mu;
  real<lower=0> A1_A0_mu;


  // this is the log-transformed SD for each population-level parameter
  real<lower=0> A1_beta_sd;
  real<lower=0> A1_rho_sd;
  real<lower=0> A1_da_sd;
  real<lower=0> A1_dl_sd;
  real<lower=0> A1_ds_sd;
  real<lower=0> A1_A0_sd;


  // population-level parameters to the second specified antigen. The 
  // parameter meanings are the same as above, just for a different antigen
  real<lower=0> A2_beta_mu;
  real<lower=0,upper=1> A2_rho_mu;
  real<lower=1> A2_da_mu;
  real<lower=1> A2_dl_mu;
  real<lower=1> A2_ds_mu;
  real<lower=0> A2_A0_mu;

  real<lower=0> A2_beta_sd;
  real<lower=0> A2_rho_sd;
  real<lower=0> A2_da_sd;
  real<lower=0> A2_dl_sd;
  real<lower=0> A2_ds_sd;
  real<lower=0> A2_A0_sd;

  // measurement error for the likelihood function 
  real<lower=0> rate;
}
```

### Transformed parameters

This block allows you to both declare and compute new parameters using
estimated parameter values.

``` stan
transformed parameters {
  // declare the decay rates for each individual
  vector<lower=0>[K] A1_r_a;
  vector<lower=0>[K] A1_r_l;
  vector<lower=0>[K] A1_r_s;

  vector<lower=0>[K] A2_r_a;
  vector<lower=0>[K] A2_r_l;
  vector<lower=0>[K] A2_r_s;
  
  vector<lower=0>[N_ind_TSI] A1_r_a_TSI;
  vector<lower=0>[N_ind_TSI] A1_r_l_TSI;
  vector<lower=0>[N_ind_TSI] A1_r_s_TSI;

  vector<lower=0>[N_ind_TSI] A2_r_a_TSI;
  vector<lower=0>[N_ind_TSI] A2_r_l_TSI;
  vector<lower=0>[N_ind_TSI] A2_r_s_TSI;


  // transform the estimated half-lives (declared in the model block) into 
  // decay rates
  A1_r_a = log(2)./A1_d_a;
  A1_r_s = log(2)./A1_d_s;
  A1_r_l = log(2)./A1_d_l;

  A2_r_a = log(2)./A2_d_a;
  A2_r_s = log(2)./A2_d_s;
  A2_r_l = log(2)./A2_d_l;
  
  A1_r_a_TSI = log(2)./A1_d_a_TSI;
  A1_r_s_TSI = log(2)./A1_d_s_TSI;
  A1_r_l_TSI = log(2)./A1_d_l_TSI;

  A2_r_a_TSI = log(2)./A2_d_a_TSI;
  A2_r_s_TSI = log(2)./A2_d_s_TSI;
  A2_r_l_TSI = log(2)./A2_d_l_TSI;
}
```

### Model

This Stan code block is where inference occurs. In the prior block, we
declared all of our parameters. Now, we conduct sampling for all the
declared parameters and fit the model to the observed values. Reasoning
behind the choice of hyperpriors is provided in the [Quick start guide
to
seropredictor](https://felbongiovanni.github.io/seropredictor/articles/getting-started.md)
vignette.

``` stan
model {
  // individual-level priors that are estimated given the population-level 
  // estimates
  
  // antigen 1
  A1_rho ~ lognormal(lognormal_mu(A1_rho_mu, A1_rho_sd), A1_rho_sd) T[0,1]; 
  // the estimate for rho has to be a proportion between 0 and 1, the T[0,1] 
  // command truncates the lognormal distribution to restrict the support
  A1_d_l ~ lognormal(lognormal_mu(A1_dl_mu, A1_dl_sd), A1_dl_sd);
  A1_d_a ~ lognormal(lognormal_mu(A1_da_mu, A1_da_sd), A1_da_sd);
  A1_d_s ~ lognormal(lognormal_mu(A1_ds_mu, A1_ds_sd), A1_ds_sd);
  A1_beta ~ lognormal(lognormal_mu(A1_beta_mu, A1_beta_sd), A1_beta_sd);
  A1_A_0 ~ lognormal(lognormal_mu(A1_A0_mu, A1_A0_sd), A1_A0_sd);

  // antigen 2
  A2_rho ~ lognormal(lognormal_mu(A2_rho_mu, A2_rho_sd), A2_rho_sd) T[0,1]; 
  // the estimate for rho has to be a proportion between 0 and 1, the T[0,1] 
  // command truncates the lognormal distribution to restrict the support
  A2_d_l ~ lognormal(lognormal_mu(A2_dl_mu, A2_dl_sd), A2_dl_sd);
  A2_d_a ~ lognormal(lognormal_mu(A2_da_mu, A2_da_sd), A2_da_sd);
  A2_d_s ~ lognormal(lognormal_mu(A2_ds_mu, A2_ds_sd), A2_ds_sd);
  A2_beta ~ lognormal(lognormal_mu(A2_beta_mu, A2_beta_sd), A2_beta_sd);
  A2_A_0 ~ lognormal(lognormal_mu(A2_A0_mu, A2_A0_sd), A2_A0_sd);
  
  
  // individual-level priors for individual we estimate TSI for
  // antigen 1
  A1_rho_TSI ~ lognormal(lognormal_mu(A1_rho_mu, A1_rho_sd), A1_rho_sd) T[0,1];
  A1_d_l_TSI ~ lognormal(lognormal_mu(A1_dl_mu, A1_dl_sd), A1_dl_sd);
  A1_d_a_TSI ~ lognormal(lognormal_mu(A1_da_mu, A1_da_sd), A1_da_sd);
  A1_d_s_TSI ~ lognormal(lognormal_mu(A1_ds_mu, A1_ds_sd), A1_ds_sd);
  A1_beta_TSI ~ lognormal(lognormal_mu(A1_beta_mu, A1_beta_sd), A1_beta_sd);
  A1_A_0_TSI ~ lognormal(lognormal_mu(A1_A0_mu, A1_A0_sd), A1_A0_sd);

  // antigen 2
  A2_rho_TSI ~ lognormal(lognormal_mu(A2_rho_mu, A2_rho_sd), A2_rho_sd) T[0,1];
  A2_d_l_TSI ~ lognormal(lognormal_mu(A2_dl_mu, A2_dl_sd), A2_dl_sd);
  A2_d_a_TSI ~ lognormal(lognormal_mu(A2_da_mu, A2_da_sd), A2_da_sd);
  A2_d_s_TSI ~ lognormal(lognormal_mu(A2_ds_mu, A2_ds_sd), A2_ds_sd);
  A2_beta_TSI ~ lognormal(lognormal_mu(A2_beta_mu, A2_beta_sd), A2_beta_sd);
  A2_A_0_TSI ~ lognormal(lognormal_mu(A2_A0_mu, A2_A0_sd), A2_A0_sd);
  
  // priors for TSI that we have tested and reported in our paper. Uncomment as
  // required to include for model fitting
  // alpha ~ normal(100, 200) T[14, 730];
  // alpha ~ gamma(2, 0.015) T[14, 730];


  // population-level priors (hyperpriors)
  // antigen 1
  A1_rho_mu ~ beta(8, 2);
  A1_dl_mu ~ lognormal(lognormal_mu(A1_dl_mean, A1_dl_SD), A1_dl_SD);
  A1_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  A1_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  A1_beta_mu ~ lognormal(lognormal_mu(A1_beta_mean, A1_beta_SD), A1_beta_SD);
  A1_A0_mu ~ lognormal(lognormal_mu(A1_A0_mean, A1_A0_SD), A1_A0_SD);

  A1_rho_sd ~ lognormal(-0.5, 0.5);
  A1_dl_sd ~ lognormal(-0.5, 0.5);
  A1_da_sd ~ lognormal(-0.5, 0.5);
  A1_ds_sd ~ lognormal(-0.5, 0.5);
  A1_beta_sd ~ lognormal(-0.5, 0.5);
  A1_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 2
  A2_rho_mu ~ beta(8, 2);
  A2_dl_mu ~ lognormal(lognormal_mu(A2_dl_mean, A2_dl_SD), A2_dl_SD);
  A2_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  A2_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  A2_beta_mu ~ lognormal(lognormal_mu(A2_beta_mean, A2_beta_SD), A2_beta_SD);
  A2_A0_mu ~ lognormal(lognormal_mu(A2_A0_mean, A2_A0_SD), A2_A0_SD);

  A2_rho_sd ~ lognormal(-0.5, 0.5);
  A2_dl_sd ~ lognormal(-0.5, 0.5);
  A2_da_sd ~ lognormal(-0.5, 0.5);
  A2_ds_sd ~ lognormal(-0.5, 0.5);
  A2_beta_sd ~ lognormal(-0.5, 0.5);
  A2_A0_sd ~ lognormal(-0.5, 0.5);

  // measurement error
  rate ~ lognormal(-0.5, 0.5);

  // model fitting process
  for (i in 1:K) { // loop through each individual
  
    // each "segment" statement pulls the relevant data for each individual 
    // from the vector of all data points fed into Stan. E.g., all sample
    // times are given to Stan in a vector where index 1--6 are the sample times
    // for individual 1, index 7--15 are the sample times for individual 2, etc.
    // to account for a ragged data structure. The "segment" statement grabs
    // the data at the correct index for each individual for sample time 
    // (time_seg), observed exposure time (tau_seg), and estimated beta
    // parameters (A*_beta_seg)
    vector[size_data[i]] time_seg = segment(times, sum(size_data[:i-1])+1, size_data[i]); 
    vector[size_tau[i]] tau_seg = segment(taus, sum(size_tau[:i-1])+1, size_tau[i]);

    vector[size_tau[i]] A1_beta_seg = segment(A1_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A2_beta_seg = segment(A2_beta, sum(size_tau[:i-1])+1, size_tau[i]);

    // calculate the first term on the right-hand side of the bi-phasic model, 
    // which is the decay of any pre-existing antibody levels over time which is
    // not reliant on an exposure time
    vector[size_data[i]] A1_pred_ab = A1_A_0[i]*exp(-A1_r_l[i]*time_seg);
    vector[size_data[i]] A2_pred_ab = A2_A_0[i]*exp(-A2_r_l[i]*time_seg);

    for (j in 1:num_elements(time_seg)) { // loop through each time point for a 
    // single individual
      for (k in 1:num_elements(tau_seg)) { // loop through each of the exposure 
      // times for the individual
      
      // calculate the model-predicted antibody level for individual i at time j
      // with exposure time k across both antigens
        A1_pred_ab[j] += biphasic_model(A1_r_a[i], A1_r_s[i], A1_r_l[i], A1_A_0[i], A1_beta_seg[k], A1_rho[i], time_seg[j], tau_seg[k]);
        A2_pred_ab[j] += biphasic_model(A2_r_a[i], A2_r_s[i], A2_r_l[i], A2_A_0[i], A2_beta_seg[k], A2_rho[i], time_seg[j], tau_seg[k]);
      }
    }
    
    // calculate the likelihood for the model-predicted antibody levels for
    // individual i across both antigens. Note that this is in vectorised form
    // (i.e., we calculate the likelihood for the full follow-up data for 
    // individual i instead of for each time point individually). This doesn't 
    // change the likelihood calculation, just the efficiency of it
    segment(A1_y, sum(size_data[:i-1])+1, size_data[i]) ~ gamma(vgamma_shape(A1_pred_ab, rate), rate);
    segment(A2_y, sum(size_data[:i-1])+1, size_data[i]) ~ gamma(vgamma_shape(A2_pred_ab, rate), rate);
  }
  
  for (n in 1:N_ind_TSI) { // loop through each individual to estimate TSI for
    
    // collect the observed sample times for one individual at a time
    vector[LLD_size_data[n]] TSI_times = segment(LLD_times, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]);
    vector[LLD_size_data[n]] A1_pred_LLD;
    vector[LLD_size_data[n]] A2_pred_LLD;

    for (s in 1:LLD_size_data[n]) { // loop through each sample time
    // calculate the model-predicted antibody titre for one individual at a time
    // across both antigens
      A1_pred_LLD[s] = biphasic_model_TSI(A1_r_a_TSI[n], A1_r_s_TSI[n], A1_r_l_TSI[n], A1_A_0_TSI[n], A1_beta_TSI[n], A1_rho_TSI[n], alpha[n], TSI_times[s]);
      A2_pred_LLD[s] = biphasic_model_TSI(A2_r_a_TSI[n], A2_r_s_TSI[n], A2_r_l_TSI[n], A2_A_0_TSI[n], A2_beta_TSI[n], A2_rho_TSI[n], alpha[n], TSI_times[s]);
    }
    
    // calculate the likelihood of the model-predicted antibody levels for each
    // individual given their multiple serological samples
    segment(A1_LLD_ab, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]) ~ gamma(vgamma_shape(A1_pred_LLD, rate), rate);
    segment(A2_LLD_ab, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]) ~ gamma(vgamma_shape(A2_pred_LLD, rate), rate);
  }
}
```

### Generated quantities

This Stan code block allows us to generate values from the posterior
estimates from each parameter. We use this to obtain the posterior
distribution for the estimated TSI for each sample collection time.

``` stan
generated quantities {
  vector<lower=0>[LLD_N] pred_TSI;

  int pos = 1;
  for (k in 1:N_ind_TSI) { // loop through each individual we estimate TSI for
    // add all posterior estimates of TSI (alpha) to the observed sample times
    // to obtain the TSI from each sample time
    pred_TSI[pos:(pos + LLD_size_data[k] - 1)] = LLD_times[pos:(pos + LLD_size_data[k] - 1)] + alpha[k];
    pos += LLD_size_data[k];
  }
}
```

## Model diagnostics

### Convergence and effective sample size

After fitting the model it is important to check the model diagnostics
to ensure that sampling was reliable with no obvious egregious problems.
Some warnings that may come up if the sampler ran into problems are
documented in the [Stan
documentation](https://mc-stan.org/learn-stan/diagnostics-warnings.html).
Even if no warnings come up after fitting, it is still good practice to
check model diagnostics. The `stan_diagnostics` function is provided to
give a quick snapshot of two key diagnostic parameters that the Stan fit
will contain: convergence and effective sample size (ESS).

The `stan diagnostics` function will provide the maximum sampling time
for the longest running chain to give an indication of the longest total
run time for model fitting. It will also provide the single largest
$`\hat{R}`$ value and the single smallest ESS value. The general rule of
thumb for these diagnostics is that $`\hat{R} \leq 1.01`$ and
$`\text{ESS} \approx 100 \times \text{no. chains}`$.

``` r

model_diagnostics <- stan_diagnostics(stan_fit)
#> The maximum sampling time (including warmup) for a chain was 97.25 minutes
#> The largest Rhat value was 1 and the smallest ESS was 5039.35
```

For detailed information about the model diagnostics, you can access the
run time for all chains:

``` r

model_diagnostics$comp_time
#>          warmup  sample
#> chain:1 592.728 5217.47
#> chain:2 600.679 4709.00
#> chain:3 609.897 5224.95
#> chain:4 594.785 5116.46
```

and the full summary statistics for each individual parameter:

``` r

head(model_diagnostics$summary_stats)
#>                 mean  se_mean       sd     2.5%      25%       50%       75%     97.5%    n_eff     Rhat
#> A1_beta[1]  4446.768 13.11311 1337.944 2385.274 3476.046  4259.759  5222.602  7540.171 10410.33 1.000522
#> A1_beta[2]  6318.597 14.49083 1947.136 3342.137 4951.587  6050.945  7369.194 10899.809 18055.34 1.000546
#> A1_beta[3] 10587.493 15.24947 1820.887 7816.833 9298.021 10324.220 11578.990 14874.805 14257.94 1.000771
#> A1_beta[4]  7276.534 15.00618 1939.991 4342.198 5914.156  6996.086  8313.167 11904.762 16713.17 1.000558
#> A1_beta[5]  6965.369 14.67150 1898.365 4079.562 5637.393  6688.659  7980.398 11425.630 16742.13 1.000482
#> A1_beta[6]  5666.532 13.69730 1636.285 3148.160 4507.303  5441.976  6584.073  9463.103 14270.79 1.000533
```

where `n_eff` is the effective sample size for each parameter and `Rhat`
is the $`\hat{R}`$ value indicating convergence.

Chain convergence can also be examined visually by plotting the
traceplot for certain model parameters. These should look like “hairy
caterpillars” if convergence is satisfactory. The y-axis is the
parameter estimate and the x-axis is the sample number. Note that by
default this function does not include warmup sampling.

``` r

traceplot(stan_fit, pars = "alpha")
```

![plot of chunk
unnamed-chunk-25](est-TSI-longitudinal-figures/unnamed-chunk-25-1.png)

plot of chunk unnamed-chunk-25

### Correlation between parameters

Correlations between parameter estimates can also be examined visually
with the `pairs` function. This will help to understand if the value of
one parameter impacts the estimation of another and identify
relationships between parameters within the model.

``` r

pairs(stan_fit, pars = c("A1_A0_mu", "A1_beta_mu", "A1_rho_mu", "A1_da_mu", "A1_ds_mu", "A1_dl_mu", "rate"))
```

![plot of chunk
unnamed-chunk-26](est-TSI-longitudinal-figures/unnamed-chunk-26-1.png)

plot of chunk unnamed-chunk-26

### Extra diagnostic measures

More extensive diagnostic measures and investigation can be conducted
with packages such a `bayesplot`, which can provide information about
divergent transitions and sample acceptance criteria. More details can
be found
[here](https://mc-stan.org/bayesplot/articles/visual-mcmc-diagnostics.html#energy-and-bayesian-fraction-of-missing-information).
Given these are complex diagnostic measures that should not be required
for simple troubleshooting/diagnostic checks, we will not go into detail
about them.

## Model posteriors

### Extracting posterior estimates

Parameter posterior values can be extracted from the Stan fit by simply
using the `extract` function in the `rstan` package. It is important to
note that the returned list will have different dimensions between
population-level parameters and individual-level parameters.

``` r

model_posteriors <- rstan::extract(stan_fit)

dim(model_posteriors$A1_A0_mu) # dimensions for a population-level parameter.
#> [1] 80000
# This will be equal to the number of sampling iterations x the number of chains


dim(model_posteriors$A1_A_0) # dimensions for an individual-level parameter.
#> [1] 80000    50
# This will be equal to (the number of sampling iterations x the number of
# chains) x the number of individuals in the longitudinal cohort
```

A summary of the posterior estimates for the model parameters can also
be viewed directly from the Stan fit.

``` r

head(summary(stan_fit)$summary)
#>                 mean  se_mean       sd     2.5%      25%       50%       75%     97.5%    n_eff     Rhat
#> A1_beta[1]  4446.768 13.11311 1337.944 2385.274 3476.046  4259.759  5222.602  7540.171 10410.33 1.000522
#> A1_beta[2]  6318.597 14.49083 1947.136 3342.137 4951.587  6050.945  7369.194 10899.809 18055.34 1.000546
#> A1_beta[3] 10587.493 15.24947 1820.887 7816.833 9298.021 10324.220 11578.990 14874.805 14257.94 1.000771
#> A1_beta[4]  7276.534 15.00618 1939.991 4342.198 5914.156  6996.086  8313.167 11904.762 16713.17 1.000558
#> A1_beta[5]  6965.369 14.67150 1898.365 4079.562 5637.393  6688.659  7980.398 11425.630 16742.13 1.000482
#> A1_beta[6]  5666.532 13.69730 1636.285 3148.160 4507.303  5441.976  6584.073  9463.103 14270.79 1.000533
```

### Visualising marginal distributions

Marginal posterior distributions for specific parameters can be plotted
using a custom function in the `seropredictor` package,
`marginal_distributions`. This is important for seeing the full
posterior distribution of the parameter/s of choice.

``` r

plot_params <- c("A1_dl_mu", "A2_dl_mu") # these must be written exactly as they are written in the Stan file
save_path <- here("case_studies/simulated_data/results/plots/")
file_name <- "marginal_dist_pop_dl_longitudinal_TSI"
marginal_distributions(model_posteriors, 
                       plot_params, 
                       selected_antigens, 
                       save_path, 
                       file_name)
```

![plot of chunk
unnamed-chunk-30](../case_studies/simulated_data/results/plots/marginal_dist_pop_dl_longitudinal_TSI.png)

plot of chunk unnamed-chunk-30

Instead of visualising, you can also obtain the important summary
statistics with some simple functions.

``` r

mean(model_posteriors$A1_dl_mu) # posterior mean
#> [1] 106.7981
median(model_posteriors$A1_dl_mu) # posterior median
#> [1] 106.4928
bayestestR::ci(model_posteriors$A1_dl_mu, 0.95) # 95% credible interval
#> 95% ETI: [96.50, 118.90]
```

Visualisation of the posterior distributions for TSI can be plotted
against the true sample time (if known) also

``` r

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

![plot of chunk
unnamed-chunk-32](est-TSI-longitudinal-figures/unnamed-chunk-32-1.png)

plot of chunk unnamed-chunk-32
