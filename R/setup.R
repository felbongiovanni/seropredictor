#' This function installs and loads all necessary libraries.
#' @export
#'
#' @author Felicia Bongiovanni
#'
install_packages <- function() {
  packages <- c("rstan",
                "dplyr",
                "purrr",
                "here",
                "ggplot2",
                "tidyr",
                "EnvStats",
                "pbmcapply",
                "ggh4x",
                "bayesplot",
                "stringr",
                "reshape2")

  missing_packages <- packages[!(packages %in% installed.packages()[, "Package"])]

  if (length(missing_packages) > 0) {
    install.packages(missing_packages, dependencies = TRUE)
  }
  lapply(packages, library, character.only = TRUE)
}
