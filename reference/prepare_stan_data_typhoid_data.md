# This function prepares the typhoid longitudinal data from Aiemjoy et al. (2022) in the appropriate format as needed for Stan as different antigens and antibody classes have different lengths.

This function prepares the typhoid longitudinal data from Aiemjoy et al.
(2022) in the appropriate format as needed for Stan as different
antigens and antibody classes have different lengths.

## Usage

``` r
prepare_stan_data_typhoid_data(dat, priors)
```

## Arguments

- dat:

  A data frame containing the longitudinal cohort data in the correct
  format.

- priors:

  A list of the chosen priors for d_l, A_0, and beta for each antigen.

## Value

A list of the input data for Stan.

## Author

Felicia Bongiovanni
