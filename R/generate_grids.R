#' This function will generate a grid of unique permutations of antigens for each individual to estimate time-since-infection for.
#'
#' @param antigens A vector of the all the possible antigens to create permutations of.
#' @param no_antigens The number of antigens to create permutations of (e.g., permutations of two antigens out of all available).
#' @param TSI_data A data frame of the cross-sectional or longitudinal data for individuals to estimate time-since-infection for.
#'
#' @return A data frame of all the possible combinations of antigens with individual data to estimate time-since-infection with.
#' @export
#'
#' @author Felicia Bongiovanni

generate_combo_grid <- function(antigens, no_antigens, TSI_data) {
  antigen_grid <- expand.grid(replicate(no_antigens,
                                        antigens,
                                        simplify = FALSE))

  if (no_antigens > 1) {
    antigen_grid <- as.data.frame(t(apply(antigen_grid, 1, sort))) %>%
      unique() %>%
      rowwise() %>%
      filter(n_distinct(c_across(everything())) == ncol(antigen_grid)) %>%
      ungroup()
  }

  antigen_grid <- antigen_grid %>%
    mutate_all(as.character)
  colnames(antigen_grid) <- paste("antigen", 1:no_antigens, sep = "_")

  combo_grid <- merge(antigen_grid,
                      TSI_data)

  return(combo_grid)
}
