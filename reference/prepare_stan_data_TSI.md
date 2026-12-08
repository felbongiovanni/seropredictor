# This function prepares longitudinal data and cross-sectional in the appropriate format as needed for Stan to estimate TSI.

This function prepares longitudinal data and cross-sectional in the
appropriate format as needed for Stan to estimate TSI.

## Usage

``` r
prepare_stan_data_TSI(dat, antigens, num, priors, stan_TSI_data)
```

## Arguments

- dat:

  A data frame containing the longitudinal cohort data in the correct
  format.

- antigens:

  A vector of the selected antigens to model the antibody response to.

- num:

  An integer of the number of antigens selected.

- priors:

  A list of the chosen priors for d_l, A_0, and beta for each antigen.

- stan_TSI_data:

  A data frame containing the cross-sectional or longitudinal data for
  individuals to estimate time-since-infection for.

## Value

A list of the input data for Stan.

## Author

Felicia Bongiovanni
