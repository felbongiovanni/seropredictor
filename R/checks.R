#' This function will check that longitudinal data is of the correct format so that it can be used in seropredictor.
#'
#' @param dat A data frame of longitudinal data.
#'
#' @return An error message if the data frame is not correctly formatted.
#' @export
#'
#' @author Felicia Bongiovanni
#'
check_longitudinal_data <- function(dat) {
  if (colnames(dat)[1] != "ID") {
    warning("ID column (1) is not labelled correctly.")
    stop()
  }
  if (colnames(dat)[2] != "sample_time") {
    warning("Sample time column (2) is not labelled correctly.")
    stop()
  }
  if (colnames(dat)[3] != "exposure_time") {
    warning("Exposure time column (3) is not labelled correctly.")
    stop()
  }
  if (!class(dat$sample_time) %in% c("numeric", "integer")) {
    warning("Sample time column is not of numeric class.")
    stop()
  }
  if (!class(dat$exposure_time) %in% c("numeric", "integer")) {
    warning("Exposure time column is not of numeric class.")
    stop()
  }
  if (sum(sapply(dat[, 4:ncol(dat)], class) == "numeric") != (ncol(dat)-3)) {
    warning("One of the columns with antibody measurements is not of numeric class.")
  }
}


#' This function will check that cross-sectional or longitudinal data is of the correct format so that it can be used to estimate time-since-infection in seropredictor.
#'
#' @param dat A data frame of cross-sectional or longitudinal data.
#'
#' @return An error message if the data frame is not correctly formatted.
#' @export
#'
#' @author Felicia Bongiovanni
#'
check_TSI_data <- function(dat) {
  if (colnames(dat)[1] != "ID") {
    warning("ID column (1) is not labelled correctly.")
    stop()
  }
  if (colnames(dat)[2] != "sample_time") {
    warning("Sample time column (2) is not labelled correctly.")
    stop()
  }
  if (!class(dat$sample_time) %in% c("numeric", "integer")) {
    warning("Sample time column is not of the correct class.")
    stop()
  }
  if (sum(sapply(dat[, 3:ncol(dat)], class) == "numeric") != (ncol(dat)-2)) {
    warning("One of the columns with antibody measurements is not of numeric class.")
  }
}





