# This function randomly generates follow-up times for each individual and creates longitudinal data for them using their individual-level parameters and the bi-phasic decay model.

This function randomly generates follow-up times for each individual and
creates longitudinal data for them using their individual-level
parameters and the bi-phasic decay model.

## Usage

``` r
create_longitudinal_data(ind_params, no_ind)
```

## Arguments

- ind_params:

  A list of lists of the individual-level parameter values for each
  individual (inner lists) for each antigen (outer lists).

- no_ind:

  An integer for the number of set individuals in the cohort.

## Value

A list of lists for each antigen (outer lists) of the model-predicted
antibody trajectories (with added noise) and follow-up time for all
individuals.

## Author

Felicia Bongiovanni
