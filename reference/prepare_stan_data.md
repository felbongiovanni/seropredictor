# This function prepares longitudinal data in the appropriate format as needed for Stan.

This function prepares longitudinal data in the appropriate format as
needed for Stan.

## Usage

``` r
prepare_stan_data(dat, antigens, num, priors)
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

## Value

A list of the input data for Stan.

## Author

Felicia Bongiovanni
