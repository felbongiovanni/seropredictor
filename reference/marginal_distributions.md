# This function extracts key summary and diagnostic information from the Stan fit to provide to the user.

This function extracts key summary and diagnostic information from the
Stan fit to provide to the user.

## Usage

``` r
marginal_distributions(stan_results, params, antigens, save_path, file_name)
```

## Arguments

- stan_results:

  A list extracted from the stanfit object of all marginal posterior
  distributions for parameters.

- params:

  A vector of the parameters chosen to plot the posterior marginal
  distributions of.

- antigens:

  A vector of the selected antigens used for modelling.

- save_path:

  A string of the save path for the plot.

## Value

Density plots saved to a file location of posterior marginal
distributions of parameters of choice.

## Author

Felicia Bongiovanni
