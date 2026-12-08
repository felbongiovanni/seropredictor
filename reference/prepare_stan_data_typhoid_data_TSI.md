# This function prepares the typhoid longitudinal data and cross-sectional in the appropriate format as needed for Stan to estimate TSI from Aiemjoy et al. (2022) in the appropriate format as needed for Stan as different antigens and antibody classes have different lengths.

This function prepares the typhoid longitudinal data and cross-sectional
in the appropriate format as needed for Stan to estimate TSI from
Aiemjoy et al. (2022) in the appropriate format as needed for Stan as
different antigens and antibody classes have different lengths.

## Usage

``` r
prepare_stan_data_typhoid_data_TSI(dat, priors, individual, TSI, TSI_data)
```

## Arguments

- dat:

  A data frame containing the longitudinal cohort data in the correct
  format.

- priors:

  A list of the chosen priors for d_l, A_0, and beta for each antigen.

- individual:

  A character of the individual to estimate time-since-infection for.

- TSI:

  A positive number of the sample time associated with the individual
  cross-sectional data to estimate.

- TSI_data:

  A data frame containing the cross-sectional or longitudinal data for
  individuals to estimate time-since-infection for.

## Value

A list of the input data for Stan.

## Author

Felicia Bongiovanni
