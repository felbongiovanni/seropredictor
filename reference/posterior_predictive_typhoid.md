# This function plots the posterior predictive distribution for an individual or individuals of interest for modelling done specifically for the typhoid data.

This function plots the posterior predictive distribution for an
individual or individuals of interest for modelling done specifically
for the typhoid data.

## Usage

``` r
posterior_predictive_typhoid(
  stan_results,
  stan_data,
  dat,
  individuals,
  antigens,
  save_path,
  file_name
)
```

## Arguments

- stan_results:

  A list extracted from the stanfit object of all marginal posterior
  distributions for parameters.

- stan_data:

  The list of data input to the stan model.

- dat:

  The longitudinal data used to model antibody kinetics.

- individuals:

  A vector of the individuals to plot.

- antigens:

  A vector of the selected antigens used for modelling.

- save_path:

  A string of the save path for the plot.

## Value

Plots of the posterior predictive distribution overlayed with the
observed data for individuals of choice.

## Author

Felicia Bongiovanni
