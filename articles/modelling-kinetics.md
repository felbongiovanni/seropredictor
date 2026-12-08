# Guide to modelling antibody kinetics

## Introduction

This vignette is to help guide users through the workflow of fitting
model parameters to serological data to understand antibody kinetics.
Here, we will also provide a general guide to the Stan code provided to
give users an idea of the different components of the Stan files and
outline each step in the modelling process. This guide will walk-through
the general outline of the scripts provided in the
**stan_scripts/antibody_kinetics_modelling/** folder, which are used for
the case study of the simulated data.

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

The longitudinal data must be in this format to pass into the
`prepare_stan_data` function. Along with the longitudinal data, there
are three arguments that must be passed to the `prepare_stan_data`
function to gather all information required for the antibody kinetics
modelling:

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
    $`d_L`$**. This will arguably be one of the more difficult parts of
    the modelling process and requires careful consideration. Of the
    three priors to decide on, $`d_L`$ would probably be the easiest to
    tackle first given there may be literature that can help inform
    half-life of long-lived plasma cells (LLPCs). Remember, this will be
    pathogen and antigen-specific. However, it will not be measurement
    specific, like $`\mathrm{A_0}`$ and $`\beta`$. The prior values for
    $`\mathrm{A_0}`$ and $`\beta`$ will heavily depend on the units used
    to measure antibody titres. For example, if serological data was
    obtained using a Luminex machine and antibody titres were measured
    in MFI, $`\mathrm{A_0}`$ and $`\beta`$ will be different to if
    serological data was obtained using ELISAs and antibody titres were
    measured in OD. Infection history for individuals should also be
    considered when deciding on $`\mathrm{A_0}`$, $`\beta`$, and
    $`d_L`$. The priors we chose for our simulated data were:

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

After confirming longitudinal data is in the correct format and selected
antigens and priors have been provided, information can go into the
appropriate function to create a list to read into Stan.

``` r

stan_data <- prepare_stan_data(longitudinal_data, selected_antigens, no_antigens, chosen_priors)
head(stan_data)
#> $N
#> [1] 400
#> 
#> $K
#> [1] 50
#> 
#> $N_tau
#> [1] 50
#> 
#> $times
#>   [1]   0  26  51  77 103 128 154 179 205 231 256 282   0  65 130 196 261 326 391   0  19  37  56  74  93 111 130 148
#>  [29] 167 185 204   0  41  81 122 162 203   0  53 106 159 212 266 319 372 425   0  29  57  86 114 143 172 200 229 257
#>  [57] 286   0  81 162 242 323 404   0  30  59  89 118 148 178 207 237   0  78 157 235 313 392 470   0  59 118 178 237
#>  [85]   0  49  97 146 194 243 291 340   0 108 216 324   0  52 103 155 206 258   0  52 103 155 207 258 310   0  48  96
#> [113] 144 191 239 287   0 100 200 300 400   0  37  75 112 149 187 224   0  31  63  94 125 157 188 220 251 282 314 345
#> [141]   0  87 174 262 349 436   0  36  72 108 144 179 215 251 287   0  53 106 159 212 264 317 370 423   0  88 176 264
#> [169] 352   0  44  88 132 176 219 263 307 351   0  25  51  76 101 127 152 178 203 228 254 279   0  67 134 201 268 335
#> [197] 402 469   0 106 212 318 424   0  26  52  78 104 131 157 183 209 235   0  74 148 223 297 371   0  44  88 132 177
#> [225] 221 265 309   0  23  46  69  92 115 138 161 184 207 230   0 121 242 364 485   0  35  70 105 139 174 209 244   0
#> [253]  63 125 188 250 313   0  59 118 178 237 296 355   0  48  97 145 193 242 290 338 387 435   0  69 137 206 274 343
#> [281] 411 480   0  21  42  63  84 105 125 146 167 188 209 230   0  82 163 245 326 408   0  21  42  63  84 105 125 146
#> [309] 167 188 209 230   0  53 105 158 210 263 315 368 420 473   0  52 104 157 209 261   0  26  52  79 105 131 157 183
#> [337] 209 236 262 288   0 102 204 306   0  36  72 108 144 180 216   0  40  80 119 159 199 239 278 318 358   0  74 149
#> [365] 223 298 372   0  77 154 230 307 384   0  57 114 171 228 285 342 399 456   0  46  92 138 184 230 275 321 367 413
#> [393] 459   0  61 122 183 244 305 366
#> 
#> $taus
#>  [1] 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
#> 
#> $size_data
#>  [1] 12  7 12  6  9 11  6  9  7  5  8  4  6  7  7  5  7 12  6  9  9  5  9 12  8  5 10  6  8 11  5  8  6  7 10  8 12  6
#> [39] 12 10  6 12  4  7 10  6  6  9 11  7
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
this to suit your modelling needs.

``` r

stan_fit <- rstan::stan(file = here(paste0("stan_scripts/antibody_kinetics_modelling/gamma_likelihood/kinetics_modelling_", no_antigens, "_antigens.stan")),
                        data = stan_data,
                        iter = 30000,
                        warmup = 10000,
                        control = control_params,
                        chains = n_chains,
                        save_warmup = FALSE,
                        seed = 123)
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
that was provided in R, and formatted in the `prepare_stan_data`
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


  // transform the estimated half-lives (declared in the model block) into 
  // decay rates
  A1_r_a = log(2)./A1_d_a;
  A1_r_s = log(2)./A1_d_s;
  A1_r_l = log(2)./A1_d_l;

  A2_r_a = log(2)./A2_d_a;
  A2_r_s = log(2)./A2_d_s;
  A2_r_l = log(2)./A2_d_l;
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
#> The maximum sampling time (including warmup) for a chain was 36.06 minutes
#> The largest Rhat value was 1 and the smallest ESS was 5311.97
```

For detailed information about the model diagnostics, you can access the
run time for all chains:

``` r

model_diagnostics$comp_time
#>          warmup  sample
#> chain:1 538.490 1624.89
#> chain:2 536.860 1600.74
#> chain:3 536.470 1601.65
#> chain:4 553.219 1074.57
```

and the full summary statistics for each individual parameter:

``` r

head(model_diagnostics$summary_stats)
#>                 mean  se_mean       sd     2.5%      25%       50%       75%     97.5%    n_eff     Rhat
#> A1_beta[1]  4464.805 13.08852 1358.673 2379.696 3477.056  4278.453  5248.005  7610.986 10775.77 1.000279
#> A1_beta[2]  6341.235 14.14537 1972.048 3345.092 4958.750  6062.302  7394.836 11016.259 19435.97 1.000272
#> A1_beta[3] 10654.578 15.21292 1866.777 7840.684 9338.717 10380.525 11654.947 15076.802 15057.74 1.000455
#> A1_beta[4]  7316.223 14.40311 1950.044 4346.554 5943.525  7035.917  8373.530 11878.222 18330.60 1.000498
#> A1_beta[5]  7016.480 14.61864 1911.337 4096.775 5673.815  6745.415  8041.223 11515.480 17094.66 1.000214
#> A1_beta[6]  5684.612 13.63250 1659.808 3146.262 4500.522  5456.640  6606.949  9583.221 14823.98 1.000425
```

where `n_eff` is the effective sample size for each parameter and `Rhat`
is the $`\hat{R}`$ value indicating convergence.

Chain convergence can also be examined visually by plotting the
traceplot for certain model parameters. These should look like “hairy
caterpillars” if convergence is satisfactory. The y-axis is the
parameter estimate and the x-axis is the sample number. Note that by
default this function does not include warmup sampling.

``` r

traceplot(stan_fit, pars = c("A1_dl_mu", "A2_dl_mu", "rate"))
```

![plot of chunk
unnamed-chunk-20](modelling-kinetics-figures/unnamed-chunk-20-1.png)

plot of chunk unnamed-chunk-20

### Correlation between parameters

Correlations between parameter estimates can also be examined visually
with the `pairs` function. This will help to understand if the value of
one parameter impacts the estimation of another and identify
relationships between parameters within the model.

``` r

pairs(stan_fit, pars = c("A1_A0_mu", "A1_beta_mu", "A1_rho_mu", "A1_da_mu", "A1_ds_mu", "A1_dl_mu", "rate"))
```

![plot of chunk
unnamed-chunk-21](modelling-kinetics-figures/unnamed-chunk-21-1.png)

plot of chunk unnamed-chunk-21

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
## This will be equal to the number of sampling iterations x the number of
# chains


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
#> A1_beta[1]  4464.805 13.08852 1358.673 2379.696 3477.056  4278.453  5248.005  7610.986 10775.77 1.000279
#> A1_beta[2]  6341.235 14.14537 1972.048 3345.092 4958.750  6062.302  7394.836 11016.259 19435.97 1.000272
#> A1_beta[3] 10654.578 15.21292 1866.777 7840.684 9338.717 10380.525 11654.947 15076.802 15057.74 1.000455
#> A1_beta[4]  7316.223 14.40311 1950.044 4346.554 5943.525  7035.917  8373.530 11878.222 18330.60 1.000498
#> A1_beta[5]  7016.480 14.61864 1911.337 4096.775 5673.815  6745.415  8041.223 11515.480 17094.66 1.000214
#> A1_beta[6]  5684.612 13.63250 1659.808 3146.262 4500.522  5456.640  6606.949  9583.221 14823.98 1.000425
```

### Visualising marginal distributions

Marginal posterior distributions for specific parameters can be plotted
using a custom function in the `seropredictor` package,
`marginal_distributions`. This is important for seeing the full
posterior distribution of the parameter/s of choice.

``` r

plot_params <- c("A1_dl_mu", "A2_dl_mu") # these must be written exactly as they are written in the Stan file
save_path <- here("case_studies/simulated_data/results/plots/")
file_name <- "marginal_dist_pop_dl"
marginal_distributions(model_posteriors, 
                       plot_params, 
                       selected_antigens, 
                       save_path, 
                       file_name)
```

![plot of chunk
unnamed-chunk-25](../case_studies/simulated_data/results/plots/marginal_dist_pop_dl.png)

plot of chunk unnamed-chunk-25

Instead of visualising, you can also obtain the important summary
statistics with some simple functions.

``` r

mean(model_posteriors$A1_dl_mu) # posterior mean
#> [1] 105.2414
median(model_posteriors$A1_dl_mu) # posterior median
#> [1] 104.9166
bayestestR::ci(model_posteriors$A1_dl_mu, 0.95) # 95% credible interval
#> 95% ETI: [94.97, 117.26]
```

### Visualising posterior predictive distributions

Posterior predictive distributions are important to visualise to see how
the closely the model-predicted antibody titres are to the observed
data. You can select multiple individuals and multiple antigens to plot
the posterior predictive distribution (PPD) for. Note that for this
specific case study, which uses the simulated data, we use the
`posterior_predictive_gamma` function. If you used a lognormal
likelihood within your Stan file, you will need to use the
`posterior_predictive_lognormal` function so the assumptions match.

``` r

set.seed(42)
ids_to_plot <- sample(unique(longitudinal_data$ID), 3)
antigens_to_plot <- selected_antigens
save_path <- here("case_studies/simulated_data/results/plots/")
file_name <- "posterior_predictives_sample"

posterior_predictive_gamma(model_posteriors, 
                           stan_data, 
                           longitudinal_data, 
                           ids_to_plot, 
                           antigens_to_plot, 
                           save_path, 
                           file_name)
#> Error in `posterior_predictive_gamma()`:
#> ! object 'selected_antigens' not found
```
