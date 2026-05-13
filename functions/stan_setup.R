#' The function 'prepare_stan_data' prepares longitudinal data in the appropriate format as needed for Stan.
#'
#' @param dat A data frame containing the longitudinal cohort data in the correct format.
#' @param antigens A vector of the selected antigens to model the antibody response to.
#' @param num An integer of the number of antigens selected.
#' @param priors A list of the chosen priors for dl, A0, and beta for each antigen.
#'
#' @return A list of the input data for Stan.
#' @export
#'
#' @author Felicia Bongiovanni

prepare_stan_data <- function(dat, antigens, num, priors) {
  ids <- unique(dat$ID)

  stan_data <- list(N = nrow(dat),
                    K = length(ids),
                    N_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      pull(count) %>%
                      sum(),
                    times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      pull(sample_time),
                    taus = dat %>%
                      arrange(match(ID, ids)) %>%
                      na.omit(exposure_time) %>%
                      pull(exposure_time),
                    size_data = dat %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      pull(count),
                    size_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      pull(count),
                    ids = ids)

  stan_data <- append(stan_data, priors)

  for (i in 1:num) {
    stan_data[[paste0("A", i, "_y")]] <- dat %>% pull(antigens[i])
  }
  return(stan_data)
}
