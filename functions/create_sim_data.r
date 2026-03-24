set.seed(123456)

#' The function 'generate_pop_params' randomly generates population-level parameter means for the set number of hypothetical antigens
#'
#' @param no_antigens An integer for the number of set antigens
#'
#' @return A tibble of the population-level model parameter values for each antigen
#' @export
#'
#' @author Felicia Bongiovanni

generate_pop_params <- function(no_antigens) {
  population_level_params <- tibble(A0_mu = rlnorm(no_antigens, meanlog = lognormal_mu(3000, 0.2), sdlog = 0.2),
                                    beta_mu = rlnorm(no_antigens, meanlog = lognormal_mu(5000, 0.2), sdlog = 0.2),
                                    rho_mu = EnvStats::rlnormTrunc(no_antigens, meanlog = lognormal_mu(0.9, 0.05), sdlog = 0.05, min = 0, max = 1),
                                    da_mu = rlnorm(no_antigens, meanlog = lognormal_mu(21, 0.1), sdlog = 0.1),
                                    ds_mu = rlnorm(no_antigens, meanlog = lognormal_mu(3.5, 0.2), sdlog = 0.2),
                                    dl_mu = rlnorm(no_antigens, meanlog = lognormal_mu(300, 0.4), sdlog = 0.4),
                                    A0_sd = sample(seq(0.2, 0.4, 0.01), no_antigens),
                                    beta_sd = sample(seq(0.2, 0.4, 0.01), no_antigens),
                                    rho_sd = sample(seq(0.1, 0.2, 0.01), no_antigens),
                                    da_sd = sample(seq(0.2, 0.4, 0.01), no_antigens),
                                    ds_sd = sample(seq(0.2, 0.4, 0.01), no_antigens),
                                    dl_sd = sample(seq(0.2, 0.4, 0.01), no_antigens))
  return(population_level_params)
}


#' The function 'generate_ind_params' randomly generates individual-level parameter means and population-level SDs for the set number of hypothetical antigens and individuals
#'
#' @param pop_params A tibble of the population-level mean values for each model parameter (columns) for each antigen (rows)
#' @param no_ind An integer for the number of set individuals in the cohort
#'
#' @return A list of lists of the individual-level parameter values for each individual (inner lists) for each antigen (outer lists)
#' @export
#'
#' @author Felicia Bongiovanni

generate_ind_params <- function(pop_params, no_ind) {
  # In parallel, generate all individual-level model parameters
  ind_params <- pbmclapply(1:nrow(pop_params),
             function(i) {
               ind_A0 <- rlnorm(no_ind, meanlog = lognormal_mu(pop_params$A0_mu[i], pop_params$A0_sd[i]), sdlog = pop_params$A0_sd[i])
               ind_beta <- rlnorm(no_ind, meanlog = lognormal_mu(pop_params$beta_mu[i], pop_params$beta_sd[i]), sdlog = pop_params$beta_sd[i])
               ind_rho <- EnvStats::rlnormTrunc(no_ind, meanlog = lognormal_mu(pop_params$rho_mu[i], pop_params$rho_sd[i]), sdlog = pop_params$rho_sd[i], min = 0, max = 1)
               ind_da <- rlnorm(no_ind, meanlog = lognormal_mu(pop_params$da_mu[i], pop_params$da_sd[i]), sdlog = pop_params$da_sd[i])
               ind_ds <- rlnorm(no_ind, meanlog = lognormal_mu(pop_params$ds_mu[i], pop_params$ds_sd[i]), sdlog = pop_params$ds_sd[i])
               ind_dl <- rlnorm(no_ind, meanlog = lognormal_mu(pop_params$dl_mu[i], pop_params$dl_sd[i]), sdlog = pop_params$dl_sd[i])
               return(list(A_0 = ind_A0, beta = ind_beta, rho = ind_rho, d_a = ind_da, d_s = ind_ds, d_l = ind_dl))
             })
  return(ind_params)
}


#' The function 'create_longitudinal_data' randomly generates follow-up times for each individual and creates longitudinal data for them using their individual-level parameters and the bi-phasic decay model
#'
#' @param ind_params A list of lists of the individual-level parameter values for each individual (inner lists) for each antigen (outer lists)
#' @param no_ind An integer for the number of set individuals in the cohort
#'
#' @return A list of lists for each antigen (outer lists) of the model-predicted antibody trajectories (with added noise) and follow-up time for all individuals
#' @export
#'
#' @author Felicia Bongiovanni

create_longitudinal_data <- function(ind_params, no_ind) {
  ind_trajectories <- list()
  # For each individual, we randomly select their total follow-up time and how many observations they have
  times <- pbmclapply(1:no_ind, function(i) {
    followup <- round(seq(0, sample(200:500, 1), length.out = sample(4:12, 1)))
    return(followup)
  })

  for (i in 1:length(ind_params)) {
    trajectories <- pbmclapply(1:no_ind, function(j) {
      ab <- biphasic_decay_model(times[[j]],
                                 0, # we assume all individuals have a single exposure at t = 0
                                 ind_params[[i]]$beta[j],
                                 ind_params[[i]]$rho[j],
                                 ind_params[[i]]$d_a[j],
                                 ind_params[[i]]$d_l[j],
                                 ind_params[[i]]$d_s[j],
                                 ind_params[[i]]$A_0[j])

      # An important step is to add noise to the model-predicted antibody titres. We do so with a gamma distribution by default.
      gr <- 0.005
      ab_noise <- rgamma(length(ab), shape = gamma_shape(ab, gr), rate = gr)
      return(ab_noise)
    })
  ind_trajectories[[paste0("antigen_", i)]] <- list(trajectories, times)
  }
  return(ind_trajectories)
}
















