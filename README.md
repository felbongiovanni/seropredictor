
<!-- README.md is generated from README.Rmd. Please edit that file -->

# seropredictor

<img src="man/figures/logo.png" align="right" width="300" alt="seropredictor website" />

<!-- badges: start -->

<!-- badges: end -->

`seropredictor` provides a hierarchical Bayesian framework within Stan
for the inference of antibody kinetics and time-since-infection from
serological data. One or more serological samples can be used for
inference, and the antibody response to multiple antigens can also be
used. Further details on the package are available in \[link to
manuscript\].

## How to install the package

You can install the development version of seropredictor from
[GitHub](https://github.com/felbongiovanni/seropredictor) with:

``` r
# install.packages("pak")
pak::pak("felbongiovanni/seropredictor")
```

## Navigation

There are three main R files that provide a template for users to use
for antibody kinetics modelling and inference of infection timing. These
are contained within the **user_scripts/** folder. This folder contains:

- **main_kinetics_modelling.R**: a template R file for users to load
  their longitudinal serological data and format it to pass to Stan for
  model fitting. Guidance on how to do so is detailed in the [modelling
  antibody kinetics
  vignette](https://felbongiovanni.github.io/seropredictor/articles/modelling-kinetics.html),
  which uses the simulated data as a case study.

- **main_TSI_cross_sec.R**: a template R file for users to load their
  serological data and format it to pass to Stan for simultaneous
  inference of antibody kinetics and time-since-infection. This is for
  the inference of time-since-infection with **one serological sample**.
  Guidance on how to do so is detailed in the [estimating
  time-since-infection with a single serological sample
  vignette](https://felbongiovanni.github.io/seropredictor/articles/est-TSI-cross-sec.html),
  which uses the simulated data as a case study.

- **main_TSI_longitudinal.R**: a template R file for users to load their
  serological data and format it to pass to Stan for simultaneous
  inference of antibody kinetics and time-since-infection. This is for
  the inference of time-since-infection with **multiple serological
  samples**. Guidance on how to do so is detailed in the [estimating
  time-since-infection with multiple serological sample
  vignette](https://felbongiovanni.github.io/seropredictor/articles/est-TSI-longitudinal.html),
  which uses the simulated data as a case study.

All Stan scripts are provided in the folder **stan_scripts/**. An
understanding of the antibody kinetics model used for fitting and choice
of priors and likelihoods is detailed in the [getting started
vignette](https://felbongiovanni.github.io/seropredictor/articles/getting-started.html).

We also provide guided vignettes with case studies of the application of
`seropredictor` to a [*Plasmodium falciparum* case
study](https://felbongiovanni.github.io/seropredictor/articles/falciparum_case_study.html)
and [typhoidal *Salmonella* case
study](https://felbongiovanni.github.io/seropredictor/articles/typhoid_case_study.html).
These vignettes use the example of using **two serological samples** for
inference of time-since-infection.
