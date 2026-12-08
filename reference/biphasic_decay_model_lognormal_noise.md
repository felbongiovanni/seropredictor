# This function calculates the boosting and bi-phasic decay of antibodies using the ODE system provided in White et al. (2014) and adds noise according to the lognormal distribution.

This function calculates the boosting and bi-phasic decay of antibodies
using the ODE system provided in White et al. (2014) and adds noise
according to the lognormal distribution.

## Usage

``` r
biphasic_decay_model_lognormal_noise(
  time,
  tau_list,
  beta_list,
  rho,
  d_a,
  d_l,
  d_s,
  A_0,
  log_sd
)
```

## Arguments

- time:

  A vector of positive observed times.

- rho:

  A real number between 0 and 1 for the proportion of short-lived plasma
  cells.

- d_a:

  A real positive number for the half-life of antibodies.

- d_l:

  A real positive number for the half-life of long-lived plasma cells.

- d_s:

  A real positive number for the half-life of short-lived plasma cells.

- A_0:

  A real positive number for the baseline (or pre-existing) antibody
  levels at t = 0.

- log_sd:

  A real positive number for the log standard deviation of the lognormal
  distribution.

- tau:

  A vector or integer of positive times of exposure (exposure being an
  infection or vaccination).

- beta:

  A vector or positive real number (input must be the same length as the
  tau parameter) for the increase in antibodies per day post exposure.

## Value

A vector the same length as the time parameter of model-predicted
antibody titres.

## Author

Felicia Bongiovanni
