# This function randomly selects a sample point for each test individual to use to estimate TSI.

This function randomly selects a sample point for each test individual
to use to estimate TSI.

## Usage

``` r
create_test_TSI_data(ind_data, no_samples)
```

## Arguments

- ind_data:

  A list of the antibody levels and observed times for each test
  individual for each antigen.

- no_samples:

  The number of samples to select (1 = cross-sectional data, \>2 =
  longitudinal data).

## Value

A tibble of the time points to estimate for each test individual and the
antibody levels for each time point.

## Author

Felicia Bongiovanni
