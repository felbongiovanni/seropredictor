# This function creates hypothetical model-predicted antibody trajectories for the generated population-level model parameters for each antigen

This function creates hypothetical model-predicted antibody trajectories
for the generated population-level model parameters for each antigen

## Usage

``` r
plot_hypothetical_antigens(population_level_params)
```

## Arguments

- population_level_params:

  A data frame of the values for each population-level parameter value.
  Each model parameter should be allocated a column. Each antigen should
  map to values for an antigen.

## Value

Saves a .png of the antibody trajectories to "plots/simulated_data/".

## Author

Felicia Bongiovanni
