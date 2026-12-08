# This function calculates the value for gamma shape parameter value for the distribution to be centered on the expected value (e.g., an antibody concentration). Note that this is for the gamma distribution parameterised by shape and rate, not by shape and scale, but can be easily adjusted for scale.

This function calculates the value for gamma shape parameter value for
the distribution to be centered on the expected value (e.g., an antibody
concentration). Note that this is for the gamma distribution
parameterised by shape and rate, not by shape and scale, but can be
easily adjusted for scale.

## Usage

``` r
gamma_shape(mean, rate)
```

## Arguments

- mean:

  A positive real number.

- rate:

  A positive real number.

## Value

The value of the shape parameter of the gamma distribution.

## Author

Felicia Bongiovanni
