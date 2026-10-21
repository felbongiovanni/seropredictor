#' This function calculates the value for lognormal mu parameter value for the distribution to be centered on the expected value (e.g., an antibody concentration).
#'
#' @param mean A positive real number.
#' @param sigma A positive real number.
#'
#' @return The value of the mu parameter of the log-normal distribution.
#' @export
#'
#' @author Felicia Bongiovanni

lognormal_mu <- function(mean, sigma) {
  return(log(mean) - sigma^2/2)
}


#' This function calculates the value for gamma shape parameter value for the distribution to be centered on the expected value (e.g., an antibody concentration). Note that this is for the gamma distribution parameterised by shape and rate, not by shape and scale, but can be easily adjusted for scale.
#'
#' @param mean A positive real number.
#' @param rate A positive real number.
#'
#' @return The value of the shape parameter of the gamma distribution.
#' @export
#'
#' @author Felicia Bongiovanni

gamma_shape <- function(mean, rate) {
  return(mean * rate)
}


#' This function calculates the boosting and bi-phasic decay of antibodies using the ODE system provided in White et al. (2014).
#'
#' @param time A vector of positive observed times.
#' @param tau A vector or integer of positive times of exposure (exposure being an infection or vaccination).
#' @param beta A vector or positive real number (input must be the same length as the tau parameter) for the increase in antibodies per day post exposure.
#' @param rho A real number between 0 and 1 for the proportion of short-lived plasma cells.
#' @param d_a A real positive number for the half-life of antibodies.
#' @param d_l A real positive number for the half-life of long-lived plasma cells.
#' @param d_s A real positive number for the half-life of short-lived plasma cells.
#' @param A_0 A real positive number for the baseline (or pre-existing) antibody levels at t = 0.
#'
#' @return A vector the same length as the time parameter of model-predicted antibody titres.
#' @export
#'
#' @author Felicia Bongiovanni

biphasic_decay_model <- function(time, tau, beta, rho, d_a, d_l, d_s, A_0) {
  N <- length(tau)
  r_a <- log(2)/d_a
  r_l <- log(2)/d_l
  r_s <- log(2)/d_s

  ab <- A_0*exp(-r_l*time)
  for(i in 1:N) {
    ab <- ab + as.numeric(time >= tau[i]) * beta[i] *
      (rho * ((exp(-r_s*(time-tau[i]))-exp(-r_a*(time-tau[i]))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time-tau[i]))-exp(-r_a*(time-tau[i]))) / (r_a-r_l)))
  }
  return(ab)
}


#' This function calculates the boosting and bi-phasic decay of antibodies using the ODE system provided in White et al. (2014) and adds noise according to the gamma distribution.
#'
#' @param time A vector of positive observed times.
#' @param tau A vector or integer of positive times of exposure (exposure being an infection or vaccination).
#' @param beta A vector or positive real number (input must be the same length as the tau parameter) for the increase in antibodies per day post exposure.
#' @param rho A real number between 0 and 1 for the proportion of short-lived plasma cells.
#' @param d_a A real positive number for the half-life of antibodies.
#' @param d_l A real positive number for the half-life of long-lived plasma cells.
#' @param d_s A real positive number for the half-life of short-lived plasma cells.
#' @param A_0 A real positive number for the baseline (or pre-existing) antibody levels at t = 0.
#' @param rate A real positive number for the rate parameter of the gamma distribution.
#'
#' @return A vector the same length as the time parameter of model-predicted antibody titres.
#' @export
#'
#' @author Felicia Bongiovanni

biphasic_decay_model_gamma_noise <- function(time, tau_list, beta_list, rho, d_a, d_l, d_s, A_0, rate) {
  N <- length(tau_list)
  r_a <- log(2)/d_a
  r_l <- log(2)/d_l
  r_s <- log(2)/d_s

  ab <- A_0*exp(-r_l*time)
  for(i in 1:N) {
    tau <- unlist(tau_list[[i]])
    beta <- unlist(beta_list[[i]])

    ab <- ab + as.numeric(time >= tau) * beta *
      (rho * ((exp(-r_s*(time-tau[i]))-exp(-r_a*(time-tau[i]))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time-tau[i]))-exp(-r_a*(time-tau[i]))) / (r_a-r_l)))
  }
  ab <- rgamma(length(ab), shape = gamma_shape(ab, rate), rate = rate)
  return(ab)
}


#' This function calculates the boosting and bi-phasic decay of antibodies using the ODE system provided in White et al. (2014) and adds noise according to the lognormal distribution.
#'
#' @param time A vector of positive observed times.
#' @param tau A vector or integer of positive times of exposure (exposure being an infection or vaccination).
#' @param beta A vector or positive real number (input must be the same length as the tau parameter) for the increase in antibodies per day post exposure.
#' @param rho A real number between 0 and 1 for the proportion of short-lived plasma cells.
#' @param d_a A real positive number for the half-life of antibodies.
#' @param d_l A real positive number for the half-life of long-lived plasma cells.
#' @param d_s A real positive number for the half-life of short-lived plasma cells.
#' @param A_0 A real positive number for the baseline (or pre-existing) antibody levels at t = 0.
#' @param log_sd A real positive number for the log standard deviation of the lognormal distribution.
#'
#' @return A vector the same length as the time parameter of model-predicted antibody titres.
#' @export
#'
#' @author Felicia Bongiovanni

biphasic_decay_model_lognormal_noise <- function(time, tau_list, beta_list, rho, d_a, d_l, d_s, A_0, log_sd) {
  N <- length(tau_list)
  r_a <- log(2)/d_a
  r_l <- log(2)/d_l
  r_s <- log(2)/d_s

  ab <- A_0*exp(-r_l*time)
  for(i in 1:N) {
    tau <- unlist(tau_list[[i]])
    beta <- unlist(beta_list[[i]])

    ab <- ab + as.numeric(time >= tau) * beta *
      (rho * ((exp(-r_s*(time-tau[i]))-exp(-r_a*(time-tau[i]))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time-tau[i]))-exp(-r_a*(time-tau[i]))) / (r_a-r_l)))
  }
  ab <- rlnorm(length(ab), meanlog = lognormal_mu(ab, log_sd), sdlog = log_sd)
  return(ab)
}

