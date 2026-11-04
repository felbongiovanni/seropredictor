#' This function prepares longitudinal data in the appropriate format as needed for Stan.
#'
#' @param dat A data frame containing the longitudinal cohort data in the correct format.
#' @param antigens A vector of the selected antigens to model the antibody response to.
#' @param num An integer of the number of antigens selected.
#' @param priors A list of the chosen priors for d_l, A_0, and beta for each antigen.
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
                      drop_na(exposure_time) %>%
                      pull(exposure_time),
                    size_data = dat %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    size_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    ids = ids)

  stan_data <- append(stan_data, priors)

  for (i in 1:num) {
    stan_data[[paste0("A", i, "_y")]] <- dat %>%
      arrange(match(ID, ids), sample_time) %>%
      pull(antigens[i])
  }
  return(stan_data)
}


#' This function prepares longitudinal data and cross-sectional in the appropriate format as needed for Stan to estimate TSI.
#'
#' @param dat A data frame containing the longitudinal cohort data in the correct format.
#' @param antigens A vector of the selected antigens to model the antibody response to.
#' @param num An integer of the number of antigens selected.
#' @param priors A list of the chosen priors for d_l, A_0, and beta for each antigen.
#' @param stan_TSI_data A data frame containing the cross-sectional or longitudinal data for individuals to estimate time-since-infection for.
#'
#' @return A list of the input data for Stan.
#' @export
#'
#' @author Felicia Bongiovanni

prepare_stan_data_TSI <- function(dat, antigens, num, priors, stan_TSI_data) {
  ids <- unique(dat$ID)
  TSI_ids <- unique(stan_TSI_data$ID)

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
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    size_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    ids = ids)

  stan_data <- append(stan_data, priors)

  avg_num_TSI_samples <- stan_TSI_data %>%
    group_by(ID) %>%
    reframe(n = n()) %>%
    pull(n) %>%
    mean()

  stan_data[["N_ind_TSI"]] <- n_distinct(stan_TSI_data$ID)
  stan_data[["TSI_ids"]] <- TSI_ids

  if (avg_num_TSI_samples > 1) {
    for (i in 1:num) {
      stan_data[[paste0("A", i, "_y")]] <- dat %>%
        arrange(match(ID, ids), sample_time) %>%
        pull(antigens[i])
      stan_data[[paste0("A", i, "_LLD_ab")]] <- stan_TSI_data %>%
        arrange(match(ID, TSI_ids), sample_time) %>%
        pull(antigens[i])
    }
    stan_data[["LLD_N"]] <- nrow(stan_TSI_data)
    stan_data[["LLD_size_data"]] <- stan_TSI_data %>%
      arrange(match(ID, TSI_ids), sample_time) %>%
      group_by(ID) %>%
      reframe(n = n()) %>%
      pull(n) %>%
      array(dim = length(.))
    stan_data[["LLD_times"]] <- stan_TSI_data %>%
      arrange(match(ID, TSI_ids), sample_time) %>%
      group_by(ID) %>%
      mutate(LLD_times = sample_time - min(sample_time, na.rm = FALSE)) %>%
      pull(LLD_times)
  } else {
    for (i in 1:num) {
      stan_data[[paste0("A", i, "_y")]] <- dat %>%
        arrange(match(ID, ids), sample_time) %>%
        pull(antigens[i])
      stan_data[[paste0("A", i, "_cross_sec_ab")]] <- stan_TSI_data %>%
        arrange(match(ID, TSI_ids), sample_time) %>%
        pull(antigens[i]) %>%
        array(dim = length(.))
    }
  }

  return(stan_data)
}


#' This function prepares the typhoid longitudinal data from Aiemjoy et al. (2022) in the appropriate format as needed for Stan as different antigens and antibody classes have different lengths.
#'
#' @param dat A data frame containing the longitudinal cohort data in the correct format.
#' @param priors A list of the chosen priors for d_l, A_0, and beta for each antigen.
#'
#' @return A list of the input data for Stan.
#' @export
#'
#' @author Felicia Bongiovanni

prepare_stan_data_typhoid_data <- function(dat, priors) {
  ids <- unique(dat$ID)

  stan_data <- list(HlyE_IgG_N = dat %>%
                      pull(HlyE_IgG) %>%
                      na.omit() %>%
                      length(),
                    HlyE_IgA_N = dat %>%
                      pull(HlyE_IgA) %>%
                      na.omit() %>%
                      length(),
                    LPS_IgG_N = dat %>%
                      pull(LPS_IgG) %>%
                      na.omit() %>%
                      length(),
                    LPS_IgA_N = dat %>%
                      pull(LPS_IgA) %>%
                      na.omit() %>%
                      length(),
                    K = length(ids),
                    N_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      pull(count) %>%
                      sum(),
                    HlyE_IgG_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgG) %>%
                      pull(sample_time),
                    HlyE_IgA_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgA) %>%
                      pull(sample_time),
                    LPS_IgG_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgG) %>%
                      pull(sample_time),
                    LPS_IgA_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgA) %>%
                      pull(sample_time),
                    HlyE_IgG_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgG) %>%
                      pull(HlyE_IgG) + 1,
                    HlyE_IgA_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgA) %>%
                      pull(HlyE_IgA) + 1,
                    LPS_IgG_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgG) %>%
                      pull(LPS_IgG) + 1,
                    LPS_IgA_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgA) %>%
                      pull(LPS_IgA) + 1,
                    taus = dat %>%
                      arrange(match(ID, ids)) %>%
                      drop_na(exposure_time) %>%
                      pull(exposure_time),
                    HlyE_IgG_size_data = dat %>%
                      drop_na(HlyE_IgG) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    HlyE_IgA_size_data = dat %>%
                      drop_na(HlyE_IgA) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    LPS_IgG_size_data = dat %>%
                      drop_na(LPS_IgG) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    LPS_IgA_size_data = dat %>%
                      drop_na(LPS_IgA) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    size_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    ids = ids)

  stan_data <- append(stan_data, priors)

  return(stan_data)
}


#' This function prepares the typhoid longitudinal data and cross-sectional in the appropriate format as needed for Stan to estimate TSI from Aiemjoy et al. (2022) in the appropriate format as needed for Stan as different antigens and antibody classes have different lengths.
#'
#' @param dat A data frame containing the longitudinal cohort data in the correct format.
#' @param priors A list of the chosen priors for d_l, A_0, and beta for each antigen.
#' @param individual A character of the individual to estimate time-since-infection for.
#' @param TSI A positive number of the sample time associated with the individual cross-sectional data to estimate.
#' @param TSI_data A data frame containing the cross-sectional or longitudinal data for individuals to estimate time-since-infection for.
#'
#' @return A list of the input data for Stan.
#' @export
#'
#' @author Felicia Bongiovanni

prepare_stan_data_typhoid_data_TSI <- function(dat, priors, individual, TSI, TSI_data) {
  ids <- unique(dat$ID)

  stan_data <- list(HlyE_IgG_N = dat %>%
                      pull(HlyE_IgG) %>%
                      na.omit() %>%
                      length(),
                    HlyE_IgA_N = dat %>%
                      pull(HlyE_IgA) %>%
                      na.omit() %>%
                      length(),
                    LPS_IgG_N = dat %>%
                      pull(LPS_IgG) %>%
                      na.omit() %>%
                      length(),
                    LPS_IgA_N = dat %>%
                      pull(LPS_IgA) %>%
                      na.omit() %>%
                      length(),
                    K = length(ids),
                    N_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      pull(count) %>%
                      sum(),
                    HlyE_IgG_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgG) %>%
                      pull(sample_time),
                    HlyE_IgA_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgA) %>%
                      pull(sample_time),
                    LPS_IgG_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgG) %>%
                      pull(sample_time),
                    LPS_IgA_times = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgA) %>%
                      pull(sample_time),
                    HlyE_IgG_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgG) %>%
                      pull(HlyE_IgG) + 1,
                    HlyE_IgA_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(HlyE_IgA) %>%
                      pull(HlyE_IgA) + 1,
                    LPS_IgG_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgG) %>%
                      pull(LPS_IgG) + 1,
                    LPS_IgA_y = dat %>%
                      arrange(match(ID, ids), sample_time) %>%
                      drop_na(LPS_IgA) %>%
                      pull(LPS_IgA) + 1,
                    taus = dat %>%
                      arrange(match(ID, ids)) %>%
                      drop_na(exposure_time) %>%
                      pull(exposure_time),
                    HlyE_IgG_size_data = dat %>%
                      drop_na(HlyE_IgG) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    HlyE_IgA_size_data = dat %>%
                      drop_na(HlyE_IgA) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    LPS_IgG_size_data = dat %>%
                      drop_na(LPS_IgG) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    LPS_IgA_size_data = dat %>%
                      drop_na(LPS_IgA) %>%
                      group_by(ID) %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    size_tau = dat %>%
                      group_by(ID) %>%
                      select(ID, exposure_time) %>%
                      na.omit() %>%
                      reframe(count = n()) %>%
                      arrange(match(ID, ids)) %>%
                      pull(count),
                    ids = ids)

  stan_data <- append(stan_data, priors)

  filtered_TSI_data <- TSI_data %>%
    filter(ID == individual,
           sample_time %in% TSI)

  if (nrow(filtered_TSI_data) == 1) {
    stan_data[["HlyE_IgG_cross_sec_ab"]] <- filtered_TSI_data %>%
      filter(sample_time == TSI) %>%
      pull(HlyE_IgG) + 1
    stan_data[["HlyE_IgA_cross_sec_ab"]] <- filtered_TSI_data %>%
      filter(sample_time == TSI) %>%
      pull(HlyE_IgA) + 1
    stan_data[["LPS_IgG_cross_sec_ab"]] <- filtered_TSI_data %>%
      filter(sample_time == TSI) %>%
      pull(LPS_IgG) + 1
    stan_data[["LPS_IgA_cross_sec_ab"]] <- filtered_TSI_data %>%
      filter(sample_time == TSI) %>%
      pull(LPS_IgA) + 1
  } else {
    stan_data[["HlyE_IgG_LLD_ab"]] <- filtered_TSI_data %>%
      arrange(sample_time) %>%
      pull(HlyE_IgG) + 1
    stan_data[["HlyE_IgA_LLD_ab"]] <- filtered_TSI_data %>%
      arrange(sample_time) %>%
      pull(HlyE_IgA) + 1
    stan_data[["LPS_IgG_LLD_ab"]] <- filtered_TSI_data %>%
      arrange(sample_time) %>%
      pull(LPS_IgG) + 1
    stan_data[["LPS_IgA_LLD_ab"]] <- filtered_TSI_data %>%
      arrange(sample_time) %>%
      pull(LPS_IgA) + 1

    LLD_times <- filtered_TSI_data %>%
      arrange(sample_time) %>%
      pull(sample_time)

    stan_data[["LLD_size"]] <- length(LLD_times)
    stan_data[["LLD_times"]] <- LLD_times - min(LLD_times)
  }


  return(stan_data)
}


