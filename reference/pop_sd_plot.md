# This function plots the posterior estimates for the population-level SDs in a grid form and plots the true simulated values on top.

This function plots the posterior estimates for the population-level SDs
in a grid form and plots the true simulated values on top.

## Usage

``` r
pop_sd_plot(stan_results)
```

## Arguments

- stan_results:

  A list extracted from a stanfit object.

- math_names:

  Labels for the population-level SD parameters.

## Value

A saved .png plot of the the posterior values against the true values
for each antigen.

## Author

Felicia Bongiovanni
