#' This function creates hypothetical model-predicted antibody trajectories for the generated population-level model parameters for each antigen
#'
#' @param population_level_params A data frame of the values for each population-level parameter value. Each model parameter should be allocated a column. Each antigen should map to values for an antigen.
#'
#' @return Saves a .png of the antibody trajectories to "plots/simulated_data/".
#' @export
#'
#' @author Felicia Bongiovanni

plot_hypothetical_antigens <- function(population_level_params) {
  times <- seq(0, 500, 1)
  predicted_antibodies <- tibble()

  # For each row (i.e., each antigen) in data frame, create model-predicted antibody trajectories and collate in data frame
  for (i in 1:nrow(population_level_params)) {
    model_output <- biphasic_decay_model(times,
                                         0,
                                         population_level_params$beta_mu[i],
                                         population_level_params$rho_mu[i],
                                         population_level_params$da_mu[i],
                                         population_level_params$dl_mu[i],
                                         population_level_params$ds_mu[i],
                                         population_level_params$A0_mu[i])

    predicted_antibodies <- rbind(predicted_antibodies,
                                  cbind(titres = model_output,
                                        times = times,
                                        antigen = paste0("Antigen ", i)))
  }

  antigen_trajectories_plot <- predicted_antibodies %>%
    mutate_at(1:2, as.numeric) %>%
    ggplot() +
    geom_line(aes(x = times,
                  y = titres,
                  colour = antigen,
                  group = antigen)) +
    xlab("Time (days)") +
    ylab("Antibody titre") +
    theme_bw() +
    theme(axis.text=element_text(size=22),
          axis.title=element_text(size=24),
          strip.text = element_text(size = 22),
          legend.text=element_text(size=20),
          legend.title=element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())

  # If save path does not exist for plots then create one
  save_path <- here::here("case_studies/simulated_data/results/plots/")
  if (!dir.exists(save_path)) {
    dir.create(save_path, recursive = TRUE)
    message("Directory ", save_path, " created.\n")
  }

  ggsave(paste0(save_path, "hypothetical_antigens_trajectories.png"),
         antigen_trajectories_plot,
         dpi = 300)

  message("Saved plot of antibody trajectories to hypothetical antigens to", here::here("case_studies/simulated_data/results/plots/"))
}


