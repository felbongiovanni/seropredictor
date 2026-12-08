# Package index

## All functions

- [`biphasic_decay_model()`](https://felbongiovanni.github.io/seropredictor/reference/biphasic_decay_model.md)
  : This function calculates the boosting and bi-phasic decay of
  antibodies using the ODE system provided in White et al. (2014).
- [`biphasic_decay_model_gamma_noise()`](https://felbongiovanni.github.io/seropredictor/reference/biphasic_decay_model_gamma_noise.md)
  : This function calculates the boosting and bi-phasic decay of
  antibodies using the ODE system provided in White et al. (2014) and
  adds noise according to the gamma distribution.
- [`biphasic_decay_model_lognormal_noise()`](https://felbongiovanni.github.io/seropredictor/reference/biphasic_decay_model_lognormal_noise.md)
  : This function calculates the boosting and bi-phasic decay of
  antibodies using the ODE system provided in White et al. (2014) and
  adds noise according to the lognormal distribution.
- [`check_TSI_data()`](https://felbongiovanni.github.io/seropredictor/reference/check_TSI_data.md)
  : This function will check that cross-sectional or longitudinal data
  is of the correct format so that it can be used to estimate
  time-since-infection in seropredictor.
- [`check_longitudinal_data()`](https://felbongiovanni.github.io/seropredictor/reference/check_longitudinal_data.md)
  : This function will check that longitudinal data is of the correct
  format so that it can be used in seropredictor.
- [`create_longitudinal_data()`](https://felbongiovanni.github.io/seropredictor/reference/create_longitudinal_data.md)
  : This function randomly generates follow-up times for each individual
  and creates longitudinal data for them using their individual-level
  parameters and the bi-phasic decay model.
- [`create_test_TSI_data()`](https://felbongiovanni.github.io/seropredictor/reference/create_test_TSI_data.md)
  : This function randomly selects a sample point for each test
  individual to use to estimate TSI.
- [`gamma_shape()`](https://felbongiovanni.github.io/seropredictor/reference/gamma_shape.md)
  : This function calculates the value for gamma shape parameter value
  for the distribution to be centered on the expected value (e.g., an
  antibody concentration). Note that this is for the gamma distribution
  parameterised by shape and rate, not by shape and scale, but can be
  easily adjusted for scale.
- [`generate_combo_grid()`](https://felbongiovanni.github.io/seropredictor/reference/generate_combo_grid.md)
  : This function will generate a grid of unique permutations of
  antigens for each individual to estimate time-since-infection for.
- [`generate_ind_params()`](https://felbongiovanni.github.io/seropredictor/reference/generate_ind_params.md)
  : This function randomly generates individual-level parameter means
  and population-level SDs for the set number of hypothetical antigens
  and individuals.
- [`generate_pop_params()`](https://felbongiovanni.github.io/seropredictor/reference/generate_pop_params.md)
  : This function randomly generates population-level parameter means
  for the set number of hypothetical antigens.
- [`install_packages()`](https://felbongiovanni.github.io/seropredictor/reference/install_packages.md)
  : This function installs and loads all necessary libraries.
- [`lognormal_mu()`](https://felbongiovanni.github.io/seropredictor/reference/lognormal_mu.md)
  : This function calculates the value for lognormal mu parameter value
  for the distribution to be centered on the expected value (e.g., an
  antibody concentration).
- [`marginal_distributions()`](https://felbongiovanni.github.io/seropredictor/reference/marginal_distributions.md)
  : This function extracts key summary and diagnostic information from
  the Stan fit to provide to the user.
- [`plot_hypothetical_antigens()`](https://felbongiovanni.github.io/seropredictor/reference/plot_hypothetical_antigens.md)
  : This function creates hypothetical model-predicted antibody
  trajectories for the generated population-level model parameters for
  each antigen
- [`pop_means_plot()`](https://felbongiovanni.github.io/seropredictor/reference/pop_means_plot.md)
  : This function plots the posterior estimates for the population-level
  means in a grid form and plots the true simulated values on top.
- [`pop_sd_plot()`](https://felbongiovanni.github.io/seropredictor/reference/pop_sd_plot.md)
  : This function plots the posterior estimates for the population-level
  SDs in a grid form and plots the true simulated values on top.
- [`posterior_predictive_gamma()`](https://felbongiovanni.github.io/seropredictor/reference/posterior_predictive_gamma.md)
  : This function plots the posterior predictive distribution for an
  individual or individuals of interest for modelling done with a gamma
  likelihood.
- [`posterior_predictive_lognormal()`](https://felbongiovanni.github.io/seropredictor/reference/posterior_predictive_lognormal.md)
  : This function plots the posterior predictive distribution for an
  individual or individuals of interest for modelling done with a
  lognormal likelihood.
- [`posterior_predictive_typhoid()`](https://felbongiovanni.github.io/seropredictor/reference/posterior_predictive_typhoid.md)
  : This function plots the posterior predictive distribution for an
  individual or individuals of interest for modelling done specifically
  for the typhoid data.
- [`prepare_stan_data()`](https://felbongiovanni.github.io/seropredictor/reference/prepare_stan_data.md)
  : This function prepares longitudinal data in the appropriate format
  as needed for Stan.
- [`prepare_stan_data_TSI()`](https://felbongiovanni.github.io/seropredictor/reference/prepare_stan_data_TSI.md)
  : This function prepares longitudinal data and cross-sectional in the
  appropriate format as needed for Stan to estimate TSI.
- [`prepare_stan_data_typhoid_data()`](https://felbongiovanni.github.io/seropredictor/reference/prepare_stan_data_typhoid_data.md)
  : This function prepares the typhoid longitudinal data from Aiemjoy et
  al. (2022) in the appropriate format as needed for Stan as different
  antigens and antibody classes have different lengths.
- [`prepare_stan_data_typhoid_data_TSI()`](https://felbongiovanni.github.io/seropredictor/reference/prepare_stan_data_typhoid_data_TSI.md)
  : This function prepares the typhoid longitudinal data and
  cross-sectional in the appropriate format as needed for Stan to
  estimate TSI from Aiemjoy et al. (2022) in the appropriate format as
  needed for Stan as different antigens and antibody classes have
  different lengths.
- [`stan_diagnostics()`](https://felbongiovanni.github.io/seropredictor/reference/stan_diagnostics.md)
  : This function extracts key summary and diagnostic information from
  the Stan fit to provide to the user.
