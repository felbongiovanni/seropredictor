# This function randomly generates individual-level parameter means and population-level SDs for the set number of hypothetical antigens and individuals.

This function randomly generates individual-level parameter means and
population-level SDs for the set number of hypothetical antigens and
individuals.

## Usage

``` r
generate_ind_params(pop_params, no_ind)
```

## Arguments

- pop_params:

  A tibble of the population-level mean values for each model parameter
  (columns) for each antigen (rows).

- no_ind:

  An integer for the number of set individuals in the cohort.

## Value

A list of lists of the individual-level parameter values for each
individual (inner lists) for each antigen (outer lists).

## Author

Felicia Bongiovanni
