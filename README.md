
<!-- README.md is generated from README.Rmd. Please edit that file -->

[![Project Status: Active – The project has reached a stable, usable
state and is being actively
developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)

# seropredictor

<img src="man/figures/seropredictor-icon.png" align="right" width="300" alt="seropredictor logo" />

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
are contained within the
[**user_scripts**](https://github.com/felbongiovanni/seropredictor/tree/main/user_scripts)
folder. This folder contains:

- [**main_kinetics_modelling.R**](https://github.com/felbongiovanni/seropredictor/blob/main/user_scripts/main_kinetics_modelling.R):
  a template R file for users to load their longitudinal serological
  data and format it to pass to Stan for model fitting. Guidance on how
  to do so is detailed in the [modelling antibody kinetics
  vignette](https://felbongiovanni.github.io/seropredictor/articles/modelling-kinetics.html),
  which uses the simulated data as a case study.

- [**main_TSI_cross_sec.R**](https://github.com/felbongiovanni/seropredictor/blob/main/user_scripts/main_TSI_cross_sec.R):
  a template R file for users to load their serological data and format
  it to pass to Stan for simultaneous inference of antibody kinetics and
  time-since-infection. This is for the inference of
  time-since-infection with **one serological sample**. Guidance on how
  to do so is detailed in the [estimating time-since-infection with a
  single serological sample
  vignette](https://felbongiovanni.github.io/seropredictor/articles/est-TSI-cross-sec.html),
  which uses the simulated data as a case study.

- [**main_TSI_longitudinal.R**](https://github.com/felbongiovanni/seropredictor/blob/main/user_scripts/main_TSI_longitudinal.R):
  a template R file for users to load their serological data and format
  it to pass to Stan for simultaneous inference of antibody kinetics and
  time-since-infection. This is for the inference of
  time-since-infection with **multiple serological samples**. Guidance
  on how to do so is detailed in the [estimating time-since-infection
  with multiple serological sample
  vignette](https://felbongiovanni.github.io/seropredictor/articles/est-TSI-longitudinal.html),
  which uses the simulated data as a case study.

All Stan scripts are provided in the folder
[**stan_scripts**](https://github.com/felbongiovanni/seropredictor/tree/main/stan_scripts).
An understanding of the antibody kinetics model used for fitting and
choice of priors and likelihoods is detailed in the [getting started
vignette](https://felbongiovanni.github.io/seropredictor/articles/getting-started.html).

We also provide guided vignettes with case studies of the application of
`seropredictor` to a [*Plasmodium falciparum* case
study](https://felbongiovanni.github.io/seropredictor/articles/falciparum_case_study.html)
and [typhoidal *Salmonella* case
study](https://felbongiovanni.github.io/seropredictor/articles/typhoid_case_study.html).
These vignettes use the example of using **two serological samples** for
inference of time-since-infection. The code for both of these case
studies can be found in the [**case_studies**
folder](https://github.com/felbongiovanni/seropredictor/tree/main/case_studies).

## Utilising parallelisation with seropredictor

If needing to use a high-performance computing cluster to run jobs
simultaneously with a job array, it is important to use the two
arguments documented in
[**user_scripts**](https://github.com/felbongiovanni/seropredictor/tree/main/user_scripts).

``` r
args <- commandArgs(trailingOnly = TRUE)
idx <- as.numeric(args[1])
```

These ensure that the job array ID is read into the R script as a
numeric value that can then be used to filter for certain
individuals/antigens by index. If you are not utilising a HPC, these
arguments can be removed.

## Future development

We plan on continuing to develop `seropredictor` to grow its
applicability in different areas. Our current plans for future
development are:

- Integrate the inference of incidence at a population-level within the
  joint hierarchical Bayesian framework

- Allow for the estimation of exposure timing within a study follow-up

- Account for censoring of serological data
