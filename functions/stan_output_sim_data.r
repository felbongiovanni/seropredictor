#' The function 'pop_means_plot' plots the posterior estimates for the population-level means in a grid form and plots the true simulated values on top.
#'
#' @param stan_results A list extracted from a stanfit object
#'
#' @return A saved .png plot of the the posterior values against the true values for each antigen
#' @export
#'
#' @author Felicia Bongiovanni

pop_means_plot <- function(stan_results) {
  math_names <- as_labeller(c("A0_mu" = "mu[A[0]]",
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
                              "dl_sd" = "sigma[d[l]]"),
                            default = label_parsed)

  for (i in 1:no_antigens) {
    pop_param_estimates <- tibble(A0_mu = stan_results[[paste0("A", i, "_A0_mu")]],
                                  beta_mu = stan_results[[paste0("A", i, "_beta_mu")]],
                                  rho_mu = stan_results[[paste0("A", i, "_rho_mu")]],
                                  ds_mu = stan_results[[paste0("A", i, "_ds_mu")]],
                                  da_mu = stan_results[[paste0("A", i, "_da_mu")]],
                                  dl_mu = stan_results[[paste0("A", i, "_dl_mu")]])


    posterior_pairs_df <- map_dfr(colnames(pop_param_estimates), function(x) {
      map_dfr(colnames(pop_param_estimates), function(y) {
        tibble(
          x_var = x,
          y_var = y,
          x_val = pop_param_estimates[[x]],
          y_val = pop_param_estimates[[y]]
        )
      })
    })

    true_pairs_df <- map_dfr(colnames(pop_params)[1:6], function(x) {
      map_dfr(colnames(pop_params)[1:6], function(y) {
        tibble(
          x_var = x,
          y_var = y,
          x_val = pop_params[[x]][i],
          y_val = pop_params[[y]][i]
        )
      })
    })

    posterior_pairs_df <- posterior_pairs_df %>%
      filter(x_var != y_var) %>%
      mutate(pairs = paste0(x_var, " + ", y_var)) %>%
      filter(pairs %in% c("A0_mu + beta_mu",
                          "A0_mu + da_mu",
                          "beta_mu + da_mu",
                          "A0_mu + dl_mu",
                          "beta_mu + dl_mu",
                          "da_mu + dl_mu",
                          "A0_mu + ds_mu",
                          "beta_mu + ds_mu",
                          "da_mu + ds_mu",
                          "dl_mu + ds_mu",
                          "A0_mu + rho_mu",
                          "beta_mu + rho_mu",
                          "da_mu + rho_mu",
                          "dl_mu + rho_mu",
                          "ds_mu + rho_mu"))

    true_pairs_df <- true_pairs_df %>%
      filter(x_var != y_var) %>%
      mutate(pairs = paste0(x_var, " + ", y_var)) %>%
      filter(pairs %in% c("A0_mu + beta_mu",
                          "A0_mu + da_mu",
                          "beta_mu + da_mu",
                          "A0_mu + dl_mu",
                          "beta_mu + dl_mu",
                          "da_mu + dl_mu",
                          "A0_mu + ds_mu",
                          "beta_mu + ds_mu",
                          "da_mu + ds_mu",
                          "dl_mu + ds_mu",
                          "A0_mu + rho_mu",
                          "beta_mu + rho_mu",
                          "da_mu + rho_mu",
                          "dl_mu + rho_mu",
                          "ds_mu + rho_mu"))

    grid_plot <- ggplot() +
      geom_point(
        data = posterior_pairs_df,
        aes(x_val, y_val),
        alpha = 0.4
      ) +
      geom_point(
        data = true_pairs_df,
        aes(x_val, y_val),
        colour = "red",
        size = 3
      ) +
      facet_grid2(y_var ~ x_var,
                  scales = "free",
                  render_empty = FALSE,
                  labeller = math_names) +
      xlab("Parameter values") +
      ylab("Parameter values") +
      theme_bw() +
      theme(axis.text=element_text(size = 16),
            axis.title=element_text(size = 18),
            strip.text = element_text(size = 18),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank()) +
      scale_y_continuous(n.breaks = 4) +
      scale_x_continuous(n.breaks = 4)

    save_path <- here::here("kinetics_modelling/simulated_data/results/plots/")
    if (!dir.exists(save_path)) {
      dir.create(save_path, recursive = TRUE)
      message("Directory ", save_path, " created.\n")
    }

    ggsave(paste0(save_path, "pop_means_antigen_", i, "_grid.png"),
           grid_plot,
           dpi = 300,
           width = 20,
           height = 10)

    message("Saved plot for population-level means for antigen ", i, " in ", save_path)
  }
}


#' The function 'pop_sd_plot' plots the posterior estimates for the population-level SDs in a grid form and plots the true simulated values on top.
#'
#' @param stan_results A list extracted from a stanfit object
#' @param math_names Labels for the population-level SD parameters
#'
#' @return A saved .png plot of the the posterior values against the true values for each antigen
#' @export
#'
#' @author Felicia Bongiovanni

pop_sd_plot <- function(stan_results) {
  math_names <- as_labeller(c("A0_mu" = "mu[A[0]]",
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
                              "dl_sd" = "sigma[d[l]]"),
                            default = label_parsed)

  for (i in 1:no_antigens) {
    pop_param_estimates <- tibble(A0_sd = stan_results[[paste0("A", i, "_A0_sd")]],
                                  beta_sd = stan_results[[paste0("A", i, "_beta_sd")]],
                                  rho_sd = stan_results[[paste0("A", i, "_rho_sd")]],
                                  ds_sd = stan_results[[paste0("A", i, "_ds_sd")]],
                                  da_sd = stan_results[[paste0("A", i, "_da_sd")]],
                                  dl_sd = stan_results[[paste0("A", i, "_dl_sd")]])


    posterior_pairs_df <- map_dfr(colnames(pop_param_estimates), function(x) {
      map_dfr(colnames(pop_param_estimates), function(y) {
        tibble(
          x_var = x,
          y_var = y,
          x_val = pop_param_estimates[[x]],
          y_val = pop_param_estimates[[y]]
        )
      })
    })

    true_pairs_df <- map_dfr(colnames(pop_params)[7:12], function(x) {
      map_dfr(colnames(pop_params)[7:12], function(y) {
        tibble(
          x_var = x,
          y_var = y,
          x_val = pop_params[[x]][i],
          y_val = pop_params[[y]][i]
        )
      })
    })

    posterior_pairs_df <- posterior_pairs_df %>%
      filter(x_var != y_var) %>%
      mutate(pairs = paste0(x_var, " + ", y_var)) %>%
      filter(pairs %in% c("A0_sd + beta_sd",
                          "A0_sd + da_sd",
                          "beta_sd + da_sd",
                          "A0_sd + dl_sd",
                          "beta_sd + dl_sd",
                          "da_sd + dl_sd",
                          "A0_sd + ds_sd",
                          "beta_sd + ds_sd",
                          "da_sd + ds_sd",
                          "dl_sd + ds_sd",
                          "A0_sd + rho_sd",
                          "beta_sd + rho_sd",
                          "da_sd + rho_sd",
                          "dl_sd + rho_sd",
                          "ds_sd + rho_sd"))

    true_pairs_df <- true_pairs_df %>%
      filter(x_var != y_var) %>%
      mutate(pairs = paste0(x_var, " + ", y_var)) %>%
      filter(pairs %in% c("A0_sd + beta_sd",
                          "A0_sd + da_sd",
                          "beta_sd + da_sd",
                          "A0_sd + dl_sd",
                          "beta_sd + dl_sd",
                          "da_sd + dl_sd",
                          "A0_sd + ds_sd",
                          "beta_sd + ds_sd",
                          "da_sd + ds_sd",
                          "dl_sd + ds_sd",
                          "A0_sd + rho_sd",
                          "beta_sd + rho_sd",
                          "da_sd + rho_sd",
                          "dl_sd + rho_sd",
                          "ds_sd + rho_sd"))

    grid_plot <- ggplot() +
      geom_point(
        data = posterior_pairs_df,
        aes(x_val, y_val),
        alpha = 0.4
      ) +
      geom_point(
        data = true_pairs_df,
        aes(x_val, y_val),
        colour = "red",
        size = 3
      ) +
      facet_grid2(y_var ~ x_var,
                  scales = "free",
                  render_empty = FALSE,
                  labeller = math_names) +
      xlab("Parameter values") +
      ylab("Parameter values") +
      theme_bw() +
      theme(axis.text=element_text(size=16),
            axis.title=element_text(size=18),
            strip.text = element_text(size = 18),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank()) +
      scale_y_continuous(n.breaks = 4) +
      scale_x_continuous(n.breaks = 4)

    save_path <- here::here("kinetics_modelling/simulated_data/results/plots/")
    if (!dir.exists(save_path)) {
      dir.create(save_path, recursive = TRUE)
      message("Directory ", save_path, " created.\n")
    }

    ggsave(paste0(save_path, "pop_sd_antigen_", i, "_grid.png"),
           grid_plot,
           dpi = 300,
           width = 20,
           height = 10)

    message("Saved plot for population-level SDs for antigen ", i, " in ", save_path)
  }
}



