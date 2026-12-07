## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----setup, include = FALSE---------------------------------------------------
devtools::document()
library(seropredictor)
install_packages()

## ----echo = FALSE-------------------------------------------------------------
longitudinal_data <- data.frame(ID = rep(1:5, c(6,5,4,8,3)),
                                sample_time = c(0, sort(sample(0:150, 5, replace = FALSE)),
                                                0, sort(sample(0:150, 4, replace = FALSE)),
                                                0, sort(sample(0:150, 3, replace = FALSE)),
                                                0, sort(sample(0:150, 7, replace = FALSE)),
                                                0, sort(sample(0:150, 2, replace = FALSE))),
                                exposure_time = c(0, 50, rep(NA, 4),
                                                  0, rep(NA, 4),
                                                  0, 100, rep(NA, 2),
                                                  0, rep(NA, 7),
                                                  0, rep(NA, 2)),
                                antigen_1 = rlnorm(sum(c(6,5,4,8,3)), meanlog = log(10000), sdlog = 0.3),
                                antigen_2 = rlnorm(sum(c(6,5,4,8,3)), meanlog = log(10000), sdlog = 0.3),
                                antigen_3 = rlnorm(sum(c(6,5,4,8,3)), meanlog = log(10000), sdlog = 0.3))

head(longitudinal_data, n = 15)

## ----echo = FALSE-------------------------------------------------------------
cross_sec_data <- data.frame(ID = rep(1:5, c(2,1,2,1,2)),
                                sample_time = c(sort(sample(20:150, 2, replace = FALSE)),
                                                sort(sample(20:150, 1, replace = FALSE)),
                                                sort(sample(20:150, 2, replace = FALSE)),
                                                sort(sample(20:150, 1, replace = FALSE)),
                                                sort(sample(20:150, 2, replace = FALSE))),
                                antigen_1 = rlnorm(sum(c(2,1,2,1,2)), meanlog = log(10000), sdlog = 0.3),
                                antigen_2 = rlnorm(sum(c(2,1,2,1,2)), meanlog = log(10000), sdlog = 0.3),
                                antigen_3 = rlnorm(sum(c(2,1,2,1,2)), meanlog = log(10000), sdlog = 0.3))

head(cross_sec_data)

