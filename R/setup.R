#' This function installs and loads all necessary libraries.
#' @export
#'
#' @author Felicia Bongiovanni
#'
install_packages <- function() {
  packages <- c("rstan",
                "tidyverse",
                "here",
                "EnvStats",
                "pbmcapply",
                "ggh4x",
                "bayesplot",
                "reshape2",
                "readxl",
                "tidymodels")

  missing_packages <- packages[!(packages %in% installed.packages()[, "Package"])]

  if (length(missing_packages) > 0) {
    install.packages(missing_packages, dependencies = TRUE)
  }
  invisible(lapply(packages, library, character.only = TRUE))
}
