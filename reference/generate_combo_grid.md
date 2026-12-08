# This function will generate a grid of unique permutations of antigens for each individual to estimate time-since-infection for.

This function will generate a grid of unique permutations of antigens
for each individual to estimate time-since-infection for.

## Usage

``` r
generate_combo_grid(antigens, no_antigens, TSI_data)
```

## Arguments

- antigens:

  A vector of the all the possible antigens to create permutations of.

- no_antigens:

  The number of antigens to create permutations of (e.g., permutations
  of two antigens out of all available).

- TSI_data:

  A data frame of the cross-sectional or longitudinal data for
  individuals to estimate time-since-infection for.

## Value

A data frame of all the possible combinations of antigens with
individual data to estimate time-since-infection with.

## Author

Felicia Bongiovanni
