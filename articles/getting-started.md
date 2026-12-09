# Quick start guide to seropredictor

## Vignette outline

This vignette serves as a step-by-step manual to use `seropredictor` and
complements the paper. This vignette is an introduction to the package
and will go over important details about data requirements and set up
for the different approaches available in the package. The three main
approaches are:

1.  Modelling of antibody kinetics

2.  Modelling of antibody kinetics and estimation of
    time-since-infection from cross-sectional data

3.  Modelling of antibody kinetics and estimation of
    time-since-infection from longitudinal data

A separate vignette article is provided for each approach listed above
to give detailed instructions and guide users for their own analysis.

## Data format

For each approach listed above, longitudinal cohort data is required for
analysis. It is only for estimating time-since-infection that a user can
provide either longitudinal data or cross-sectional data for prediction.
The `seropredictor` packages handles longitudinal data assuming that it
is **ragged** – that is, there will not be an equal number of samples
across all individuals. Longitudinal data is expected to be given as
input in with the following columns:

1.  **ID:** this column can be *numeric* (if IDs are integers) or
    *character* (if IDs are names/labels). It is expected that each
    unique individual has their own ID.

2.  **sample_time:** this column must be *numeric* and must include the
    time that each sample was taken. It is expected that individuals
    will have at least two samples.

3.  **exposure_time:** this column must be *numeric* and must include
    the time that the individual experienced an exposure event (i.e.,
    infection or vaccination). A single individual can experience
    multiple exposures. It is a requirement that the number of sample
    times exceeds the number of exposure times for each individual.

4.  **4 onward are numeric and must be real numbers of antibody titres
    to specific antigens.** Each column should be labelled for a unique
    antigen. E.g., “spike”, “RBD”, “NP” would be columns 4-6. An example
    is shown below:

&nbsp;

    #>    ID sample_time exposure_time antigen_1 antigen_2 antigen_3
    #> 1   1           0             0 15535.453  5557.466 13334.722
    #> 2   1          80            50  7627.524  9275.777 14842.781
    #> 3   1         101            NA 10377.523 11606.078  5502.686
    #> 4   1         107            NA  9585.267 11416.747 10527.450
    #> 5   1         109            NA  8737.044  8671.440 11216.023
    #> 6   1         123            NA  8611.276  6835.108  7846.801
    #> 7   2           0             0  8459.859 15414.296  6638.642
    #> 8   2          51            NA  8232.652 13403.898 22493.137
    #> 9   2          79            NA  9351.359  7985.011  8423.011
    #> 10  2         106            NA 15826.163 13045.013 10284.602
    #> 11  2         126            NA  8395.351  5015.845  9091.467
    #> 12  3           0             0  9756.275 11970.545 10817.220
    #> 13  3          36           100 14061.555 13666.643 12062.113
    #> 14  3         100            NA 14095.496  9545.729  8219.115
    #> 15  3         148            NA 13006.762  9652.064 15770.084

If taking approach (2) or (3), additional data is also required for each
individual and sample time the user wants to estimate the
time-since-infection for. There can either be a single sample
(cross-sectional) or multiple samples per individual for the estimation
of TSI. The format of the data is expected to be the similar to that of
the longitudinal data, just with the removal of the `exposure_time`
column, as per below:

    #>   ID sample_time antigen_1 antigen_2 antigen_3
    #> 1  1         117 10539.778 10926.740  9641.433
    #> 2  1         141 16246.169  9401.642  8747.352
    #> 3  2         147 11903.804 10061.892  9453.179
    #> 4  3          63  9239.959 10808.319 10767.392
    #> 5  3         115 13660.488  8499.578 10256.108
    #> 6  4         138  8369.518 13993.555 10224.749

If the sample time of the sample is unknown and the user is not looking
to recover a known sample time but predict an unknown sample time, just
put `NA` in the `sample_time` column. Note that this only applies to
cross-sectional data. If there are multiple samples for an individual,
sample times must be provided.

## Antibody kinetics model

For all approaches that use a Bayesian framework we use a bi-phasic
decay model established by [White et al.
(2014)](https://doi.org/10.1093/infdis/jiu219) to capture the production
of antibodies upon exposure followed by their bi-phasic decay. The model
is described by

``` math
 A(t) = \mathrm{A_0} e^{-\lambda_L t} + \sum_{j=1}^{E} H(t - \tau_j) \times \beta_j \bigg[\,
            \frac{\rho}{\lambda_A-\lambda_S}(e^{-\lambda_S(t-\tau_j)}-e^{-\lambda_A(t-\tau_j)}) + \frac{1-\rho}{\lambda_A-\lambda_L}(e^{-\lambda_L(t-\tau_j)}-e^{-\lambda_A(t-\tau_j)})\bigg]
```

where

- $`\mathrm{A_0}`$ is the level of pre-existing antibodies before
  exposure (in the unit of the antibody titres in the data (e.g., MFI))
- $`\lambda_L`$ is the decay rate of long-lived plasma cells
- $`t`$ is the observed sample times from the data
- $`E`$ is a known value (i.e., not estimated from the data) of the
  number of exposures an individual has had within the study period
- $`\tau`$ is the exposure times for the individual (note that this is
  assumed to be known for modelling antibody kinetics, but is estimated
  for the other approaches when estimating time-since-infection. There
  are more details on this in the relevant guides)
- $`H(t - \tau)`$ is the Heaviside function that returns 1 if observed
  time $`t`$ is greater than or equal to exposure time $`\tau`$,
  otherwise it returns 0
- $`\beta`$ is the increase in antibodies post-exposure (in the unit of
  the antibody titres in the data (e.g., MFI))
- $`\rho`$ is the proportion of the plasma cell population that is
  short-lived
- $`\lambda_A`$ is the rate of decay of the antibodies
- $`\lambda_S`$ is the rate of decay of the short-lived plasma cells
- $`\lambda_L`$ is the rate of decay of the long-lived plasma cells

Noting that the decay rate for each immune component is related to its
half-life by

``` math
    \lambda_x = \frac{\log(2)}{t_{1/2}^x} \qquad \bigl(x \in \{S, L, A\}\bigr),
```

where $`t_{1/2}^x`$ denotes the half-life of the component $`x`$.

## Choice of priors

By default, we allow users of `seropredictor` to input their own
population-level priors for model parameters relating to the
pre-existing level of antibody titres before exposure
($`\mathrm{A_0}`$), the increase in antibodies upon exposure
($`\beta`$), and the half-life of long-lived plasma cells ($`d_L`$).
These parameters are the most variable across different antigens and
diseases and will require careful consideration. We reason that other
model parameters such as the half-life of antibodies (normally assumed
to be IgG) ($`d_A`$) and the half-life of short-lived plasma cells
($`d_S`$) are well supported by the literature and are assumed to remain
fairly consistent across different antigens and diseases, so we set
these by default for users. Additionally, the model parameter to
designate the proportion of plasma cells that are short-lived ($`\rho`$)
is set for users. Users are welcome to change these priors but it will
require modification within the Stan script.

We assume that the half-life of an IgG antibody ($`d_A`$) has a mean of
21 days and follows a lognormal distribution parameterised by $`\mu`$
and $`\sigma`$, giving

``` math
 d_A \sim \mathrm{LogNormal}(\log{(21)} - \frac{0.1^2}{2}, 0.1) 
```

as a prior, where $`\mu = \log{(21)} - \frac{0.1^2}{2}`$, to ensure the
mean of the distribution is equal to our expected value of 21, and
$`\sigma = 0.1`$. We reason that 0.1 is an appropriate standard
deviation as the 95% quantile interval of the distribution is \[17.71,
25.41\], which accounts for antibodies that may be shorter or longer
lived.

We also assume the half-life of short-lived plasma cells ($`d_S`$)
follows a lognormal distribution of

``` math
 d_S \sim \mathrm{LogNormal}(\log{(3.5)} - \frac{0.25^2}{2}, 0.25) 
```

where the mean is expected to be 3.5 days and $`\sigma = 0.25`$. We
reason that 0.25 is an appropriate standard deviation as the 95%
quantile interval of the distribution is \[2.25, 5.55\], which accounts
for cells that may be shorter or longer lived.

Finally, we assume the prior distribution for the proportion of
short-lived plasma cells ($`\rho`$) to be

``` math
 \rho \sim \mathrm{Beta}(8, 2) 
```

which has a 95% quantile interval of \[0.52, 0.97\]. We deem this
appropriate as we assume, given the literature, that the majority of the
plasma cell response to infection would be the short-lived component
rather than the long-lived component.

We also set priors for parameters determining standard deviations from
population-level mean and measurement error (all of these parameters are
represented below by $`\theta`$) to be

``` math
 \theta \sim \mathrm{LogNormal}(-0.5, 0.5) 
```

which is similar to a truncated $`\mathrm{Normal}(0, 1)`$ but with a
heavier right tail to allow for greater deviation from the mean, which
may be important for parameters such as $`\beta`$ and $`A_0`$. Of
course, users are welcome to modify all of these within the Stan code if
they feel is necessary.

We choose a lognormal distribution as the distribution for all of our
priors at the population-level with the exception of $`\rho`$ given its
bound of \[0, 1\]. Users will be asked by default to input into a list
in R their choice of mean and standard deviation for the
population-level priors of $`\mathrm{A_0}, \beta`$ and $`d_L`$ that are
appropriate for a lognormal distribution. Individual-level parameters
are also assumed to have a lognormal distribution and are estimated
given the population-level mean of the respective parameter and the
estimated standard deviation.

It is *very important* to check with the Stan documentation how they
parameterise probability distributions. For example, by default, the
lognormal distribution in Stan is parameterised by $`\mu`$ and
$`\sigma`$ to give $`\mathrm{LogNormal}(\mu, \sigma)`$, it is not
$`\mathrm{LogNormal}(\mu, \sigma^2)`$. This will be important when
deciding priors.

## Choice of likelihood

The `seropredictor` package has been applied to serological data from
both Luminex multiplex bead assays and ELISA assays. Given that the
measurement error for these assays is proportional to the magnitude of
the reading, either a gamma distribution or a lognormal distribution
seem reasonable to appropriately account for data being positively
distributed and variance being proportional to mean. We offer users
pre-written Stan scripts with both a gamma likelihood and lognormal
likelihood. It is up to user discretion and personalisation to the
distribution of their data for which one to choose, if unsure, by
default we recommend the lognormal.
