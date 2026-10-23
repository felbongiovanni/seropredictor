#' This function extracts key summary and diagnostic information from the Stan fit to provide to the user.
#'
#' @param stan_fit A stanfit object.
#'
#' @return Key diagnostic and summary information of the stanfit.
#' @export
#'
#' @author Felicia Bongiovanni

stan_diagnostics <- function(stan_fit) {
  diagnostics <- rstan::summary(stan_fit)$summary
  run_time <- get_elapsed_time(stan_fit)

  message("The maximum sampling time (including warmup) for a chain was ",
          round(max(rowSums(run_time))/60, 2), " minutes")
  message("The largest Rhat value was ",
          round(max(diagnostics[,10], na.rm = TRUE), 2), " and the smallest ESS was ",
          round(min(diagnostics[,9], na.rm = TRUE), 2))

  return(list(summary_stats = diagnostics,
              comp_time = run_time))
}


#' This function extracts key summary and diagnostic information from the Stan fit to provide to the user.
#'
#' @param stan_results A list extracted from the stanfit object of all marginal posterior distributions for parameters.
#' @param params A vector of the parameters chosen to plot the posterior marginal distributions of.
#' @param antigens A vector of the selected antigens used for modelling.
#' @param save_path A string of the save path for the plot.
#'
#' @return Density plots saved to a file location of posterior marginal distributions of parameters of choice.
#' @export
#'
#' @author Felicia Bongiovanni

marginal_distributions <- function(stan_results, params, antigens, save_path, file_name) {
  math_names <- c("A0_mu" = "mu[A[0]]",
                  "beta_mu" = "mu[beta]",
                  "rho_mu" = "mu[rho]",
                  "da_mu" = "mu[d[a]]",
                  "ds_mu" = "mu[d[s]]",
                  "dl_mu" = "mu[d[l]]",
                  "A0_sd" = "sigma[A[0]]",
                  "beta_sd" = "sigma[beta]",
                  "rho_sd" = "sigma[rho]",
                  "da_sd" = "sigma[d[a]]",
                  "ds_sd" = "sigma[d[s]]",
                  "dl_sd" = "sigma[d[l]]",
                  "rate" = "phi")

  plot_data <- tibble()

  for (param in params) {
    if (param == "rate") {
      param_label <- "rate"
    } else {
      split <- unlist(strsplit(param, "_"))
      antigen_no <- as.numeric(str_extract(split[1], "\\d+"))
      param_label <- paste0(antigens[antigen_no], ":~", math_names[paste0(split[2], "_", split[3])])
    }

    plot_data <- rbind(plot_data,
                       tibble(model_param = param_label,
                              posteriors = unlist(stan_results[param])))
  }

  posterior_densities <- plot_data %>%
    ggplot() +
    geom_density(aes(x = posteriors)) +
    facet_wrap(model_param ~ .,
               labeller = label_parsed,
               scales = "free",
               ncol = 4) +
    xlab("Parameter value") +
    ylab("Probability density") +
    theme_bw() +
    theme(axis.text=element_text(size=15),
          axis.title=element_text(size=16),
          strip.text = element_text(size=15),
          legend.text=element_text(size=15),
          legend.title=element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())

  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
    message("Directory ", save_path, " created.\n")
  }

  ggsave(paste0(save_path, file_name, ".png"),
         posterior_densities,
         dpi = 300,
         width = 20,
         height = 10)

  message("Saved plot in ", save_path)
}


#' This function plots the posterior predictive distribution for an individual or individuals of interest for modelling done with a gamma likelihood.
#'
#' @param stan_results A list extracted from the stanfit object of all marginal posterior distributions for parameters.
#' @param stan_data The list of data input to the stan model.
#' @param dat The longitudinal data used to model antibody kinetics.
#' @param individuals A vector of the individuals to plot.
#' @param antigens A vector of the selected antigens used for modelling.
#' @param save_path A string of the save path for the plot.
#'
#' @return Plots of the posterior predictive distribution overlayed with the observed data for individuals of choice.
#' @export
#'
#' @author Felicia Bongiovanni

posterior_predictive_gamma <- function(stan_results, stan_data, dat, individuals, antigens, save_path, file_name) {
  gen_plot_data <- tibble()
  obs_plot_data <- tibble()

  for (id in individuals) {
    for (antigen in antigens) {
      ind_obs <- dat %>%
        filter(ID == id)

      id_idx <- which(unique(dat$ID) == id)

      if (id_idx == 1) {
        beta_idx <- 1:stan_data$size_tau[id_idx]
      } else {
        beta_idx <- (sum(stan_data$size_tau[1:(id_idx-1)])+1):(sum(stan_data$size_tau[1:(id_idx-1)]) + stan_data$size_tau[id_idx])
      }

      no_antigen <- which(selected_antigens == antigen)

      ind_posteriors <- list(A_0 = stan_results[[paste0("A", no_antigen, "_A_0")]][, id_idx],
                             beta = stan_results[[paste0("A", no_antigen, "_beta")]][, beta_idx] %>% as.data.frame() %>% as.list(),
                             rho = stan_results[[paste0("A", no_antigen, "_rho")]][, id_idx],
                             d_a = stan_results[[paste0("A", no_antigen, "_d_a")]][, id_idx],
                             d_s = stan_results[[paste0("A", no_antigen, "_d_s")]][, id_idx],
                             d_l = stan_results[[paste0("A", no_antigen, "_d_l")]][, id_idx])

      traj_times <- c(0:19, seq(20, max(ind_obs$sample_time)+20, 10))

      pred_abs <- mclapply(traj_times,
                             biphasic_decay_model_gamma_noise,
                             ind_obs %>%
                               pull(exposure_time) %>%
                               na.omit() %>%
                               sort() %>%
                               as.list(),
                             ind_posteriors$beta,
                             ind_posteriors$rho,
                             ind_posteriors$d_a,
                             ind_posteriors$d_l,
                             ind_posteriors$d_s,
                             ind_posteriors$A_0,
                             stan_results$rate, mc.cores = 1)

      pred_abs <- mcmapply(function(x) {sapply(pred_abs, "[[", x)}, 1:length(stan_results$A1_A0_mu), mc.cores = 1)

      gen_plot_data <- rbind(gen_plot_data,
                         tibble(ID = id,
                                antigen = antigen,
                                ab_level = pred_abs %>%
                                  melt() %>%
                                  pull(value),
                                time = rep(traj_times, length(stan_results$A1_A0_mu))))

      obs_plot_data <- rbind(obs_plot_data,
                             tibble(ID = id,
                             antigen = antigen,
                             ab_level = ind_obs %>%
                               pull(antigen),
                             time = ind_obs %>%
                               pull(sample_time)))
    }
  }

  plot_data <- gen_plot_data %>%
    group_by(time, ID, antigen) %>%
    reframe(med = median(ab_level),
            lower_CI = unlist(bayestestR::ci(ab_level))[2],
            upper_CI = unlist(bayestestR::ci(ab_level))[3])

  PPD <- ggplot() +
    geom_point(data = obs_plot_data,
               aes(x = time,
                   y = ab_level,
                   colour = "Observed data")) +
    geom_line(data = plot_data,
              aes(x = time,
                  y = med,
                  colour = "Posterior predictive\nmedian")) +
    geom_ribbon(data = plot_data,
                aes(x = time,
                    ymin = lower_CI,
                    ymax = upper_CI,
                    fill = "95% posterior\npredictive interval"),
                alpha = 0.2) +
    facet_grid(antigen ~ ID,
               scales = "free") +
    xlab("Sample time (days)") +
    ylab("Antibody level") +
    theme_bw() +
    theme(axis.text=element_text(size=15),
          axis.title=element_text(size=16),
          strip.text = element_text(size=15),
          legend.text=element_text(size=15),
          legend.title=element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) +
    scale_colour_manual(values = c("Observed data" = "black", "Posterior predictive\nmedian" = "black")) +
    scale_fill_manual(values = c("95% posterior\npredictive interval" = "blue"))

  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
    message("Directory ", save_path, " created.\n")
  }

  ggsave(paste0(save_path, file_name, ".png"),
         PPD,
         dpi = 300,
         width = 20,
         height = 10)

  message("Saved plot in ", save_path)

  PPD
}


#' This function plots the posterior predictive distribution for an individual or individuals of interest for modelling done with a lognormal likelihood.
#'
#' @param stan_results A list extracted from the stanfit object of all marginal posterior distributions for parameters.
#' @param stan_data The list of data input to the stan model.
#' @param dat The longitudinal data used to model antibody kinetics.
#' @param individuals A vector of the individuals to plot.
#' @param antigens A vector of the selected antigens used for modelling.
#' @param save_path A string of the save path for the plot.
#'
#' @return Plots of the posterior predictive distribution overlayed with the observed data for individuals of choice.
#' @export
#'
#' @author Felicia Bongiovanni

posterior_predictive_lognormal <- function(stan_results, stan_data, dat, individuals, antigens, save_path, file_name) {
  gen_plot_data <- tibble()
  obs_plot_data <- tibble()

  for (id in individuals) {
    for (antigen in antigens) {
      ind_obs <- dat %>%
        filter(ID == id)

      id_idx <- which(stan_data$ids == id)

      if (id_idx == 1) {
        beta_idx <- 1:stan_data$size_tau[id_idx]
      } else {
        beta_idx <- (sum(stan_data$size_tau[1:(id_idx-1)])+1):(sum(stan_data$size_tau[1:(id_idx-1)]) + stan_data$size_tau[id_idx])
      }

      no_antigen <- which(selected_antigens == antigen)

      ind_posteriors <- list(A_0 = stan_results[[paste0("A", no_antigen, "_A_0")]][, id_idx],
                             beta = stan_results[[paste0("A", no_antigen, "_beta")]][, beta_idx] %>% as.data.frame() %>% as.list(),
                             rho = stan_results[[paste0("A", no_antigen, "_rho")]][, id_idx],
                             d_a = stan_results[[paste0("A", no_antigen, "_d_a")]][, id_idx],
                             d_s = stan_results[[paste0("A", no_antigen, "_d_s")]][, id_idx],
                             d_l = stan_results[[paste0("A", no_antigen, "_d_l")]][, id_idx])

      traj_times <- c(0:19, seq(20, max(ind_obs$sample_time)+20, 10))

      pred_abs <- mclapply(traj_times,
                           biphasic_decay_model_lognormal_noise,
                           ind_obs %>%
                             pull(exposure_time) %>%
                             na.omit() %>%
                             sort() %>%
                             as.list(),
                           ind_posteriors$beta,
                           ind_posteriors$rho,
                           ind_posteriors$d_a,
                           ind_posteriors$d_l,
                           ind_posteriors$d_s,
                           ind_posteriors$A_0,
                           stan_results$log_sd, mc.cores = 1)

      pred_abs <- mcmapply(function(x) {sapply(pred_abs, "[[", x)}, 1:length(stan_results$A1_A0_mu), mc.cores = 1)

      gen_plot_data <- rbind(gen_plot_data,
                             tibble(ID = id,
                                    antigen = antigen,
                                    ab_level = pred_abs %>%
                                      melt() %>%
                                      pull(value),
                                    time = rep(traj_times, length(stan_results$A1_A0_mu))))

      obs_plot_data <- rbind(obs_plot_data,
                             tibble(ID = id,
                                    antigen = antigen,
                                    ab_level = ind_obs %>%
                                      pull(antigen),
                                    time = ind_obs %>%
                                      pull(sample_time)))
    }
  }

  plot_data <- gen_plot_data %>%
    group_by(time, ID, antigen) %>%
    reframe(med = median(ab_level),
            lower_CI = unlist(bayestestR::ci(ab_level))[2],
            upper_CI = unlist(bayestestR::ci(ab_level))[3])

  PPD <- ggplot() +
    geom_point(data = obs_plot_data,
               aes(x = time,
                   y = ab_level,
                   colour = "Observed data")) +
    geom_line(data = plot_data,
              aes(x = time,
                  y = med,
                  colour = "Posterior predictive\nmedian")) +
    geom_ribbon(data = plot_data,
                aes(x = time,
                    ymin = lower_CI,
                    ymax = upper_CI,
                    fill = "95% posterior\npredictive interval"),
                alpha = 0.2) +
    facet_grid(antigen ~ ID,
               scales = "free") +
    xlab("Sample time (days)") +
    ylab("Antibody level") +
    theme_bw() +
    theme(axis.text=element_text(size=15),
          axis.title=element_text(size=16),
          strip.text = element_text(size=15),
          legend.text=element_text(size=15),
          legend.title=element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) +
    scale_colour_manual(values = c("Observed data" = "black", "Posterior predictive\nmedian" = "black")) +
    scale_fill_manual(values = c("95% posterior\npredictive interval" = "blue"))

  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
    message("Directory ", save_path, " created.\n")
  }

  ggsave(paste0(save_path, file_name, ".png"),
         PPD,
         dpi = 300,
         width = 20,
         height = 10)

  message("Saved plot in ", save_path)

  PPD
}


#' This function plots the posterior predictive distribution for an individual or individuals of interest for modelling done specifically for the typhoid data.
#'
#' @param stan_results A list extracted from the stanfit object of all marginal posterior distributions for parameters.
#' @param stan_data The list of data input to the stan model.
#' @param dat The longitudinal data used to model antibody kinetics.
#' @param individuals A vector of the individuals to plot.
#' @param antigens A vector of the selected antigens used for modelling.
#' @param save_path A string of the save path for the plot.
#'
#' @return Plots of the posterior predictive distribution overlayed with the observed data for individuals of choice.
#' @export
#'
#' @author Felicia Bongiovanni

posterior_predictive_typhoid <- function(stan_results, stan_data, dat, individuals, antigens, save_path, file_name) {
  gen_plot_data <- tibble()
  obs_plot_data <- tibble()

  for (id in individuals) {
    for (antigen in antigens) {
      ind_obs <- dat %>%
        filter(ID == id)

      id_idx <- which(stan_data$ids == id)

      if (id_idx == 1) {
        beta_idx <- 1:stan_data$size_tau[id_idx]
      } else {
        beta_idx <- (sum(stan_data$size_tau[1:(id_idx-1)])+1):(sum(stan_data$size_tau[1:(id_idx-1)]) + stan_data$size_tau[id_idx])
      }

      ind_posteriors <- list(A_0 = stan_results[[paste0(antigen, "_A_0")]][, id_idx],
                             beta = stan_results[[paste0(antigen, "_beta")]][, beta_idx] %>% as.data.frame() %>% as.list(),
                             rho = stan_results[[paste0(antigen, "_rho")]][, id_idx],
                             d_a = stan_results[[paste0(antigen, "_d_a")]][, id_idx],
                             d_s = stan_results[[paste0(antigen, "_d_s")]][, id_idx],
                             d_l = stan_results[[paste0(antigen, "_d_l")]][, id_idx])

      traj_times <- c(0:19, seq(20, max(ind_obs$sample_time)+20, 10))

      pred_abs <- mclapply(traj_times,
                           biphasic_decay_model_lognormal_noise,
                           ind_obs %>%
                             pull(exposure_time) %>%
                             na.omit() %>%
                             sort() %>%
                             as.list(),
                           ind_posteriors$beta,
                           ind_posteriors$rho,
                           ind_posteriors$d_a,
                           ind_posteriors$d_l,
                           ind_posteriors$d_s,
                           ind_posteriors$A_0,
                           stan_results$log_sd, mc.cores = 1)

      pred_abs <- mcmapply(function(x) {sapply(pred_abs, "[[", x)}, 1:length(stan_results$log_sd), mc.cores = 1)

      gen_plot_data <- rbind(gen_plot_data,
                             tibble(ID = id,
                                    antigen = antigen,
                                    ab_level = pred_abs %>%
                                      melt() %>%
                                      pull(value),
                                    time = rep(traj_times, length(stan_results$log_sd))))

      obs_plot_data <- rbind(obs_plot_data,
                             tibble(ID = id,
                                    antigen = antigen,
                                    ab_level = ind_obs %>%
                                      pull(antigen),
                                    time = ind_obs %>%
                                      pull(sample_time)))
    }
  }

  plot_data <- gen_plot_data %>%
    group_by(time, ID, antigen) %>%
    reframe(med = median(ab_level),
            lower_CI = unlist(bayestestR::ci(ab_level))[2],
            upper_CI = unlist(bayestestR::ci(ab_level))[3])

  PPD <- ggplot() +
    geom_point(data = obs_plot_data,
               aes(x = time,
                   y = ab_level,
                   colour = "Observed data")) +
    geom_line(data = plot_data,
              aes(x = time,
                  y = med,
                  colour = "Posterior predictive\nmedian")) +
    geom_ribbon(data = plot_data,
                aes(x = time,
                    ymin = lower_CI,
                    ymax = upper_CI,
                    fill = "95% posterior\npredictive interval"),
                alpha = 0.2) +
    facet_grid(antigen ~ ID,
               scales = "free") +
    xlab("Sample time (days)") +
    ylab("Antibody level") +
    theme_bw() +
    theme(axis.text=element_text(size=15),
          axis.title=element_text(size=16),
          strip.text = element_text(size=15),
          legend.text=element_text(size=15),
          legend.title=element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) +
    scale_colour_manual(values = c("Observed data" = "black", "Posterior predictive\nmedian" = "black")) +
    scale_fill_manual(values = c("95% posterior\npredictive interval" = "blue"))

  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
    message("Directory ", save_path, " created.\n")
  }

  ggsave(paste0(save_path, file_name, ".png"),
         PPD,
         dpi = 300,
         width = 20,
         height = 10)

  message("Saved plot in ", save_path)

  PPD
}







