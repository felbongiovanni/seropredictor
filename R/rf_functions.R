rf_regression <- function(rf_training, test_data, num_antigens) {
  rf_results <- list()
  ### Hyperparameter tuning ####################################################################################################################################
  start_training <- Sys.time()

  message("Starting hyperparameter tuning")
  cv_folds <- vfold_cv(rf_training, v = 10, repeats = 5, strata = sample_time)
  def_recipe <- recipe(sample_time ~ ., data = rf_training)

  tune_spec <- rand_forest() %>%
    set_args(trees = 1000, min_n = tune(), mtry = num_antigens) %>% # set the tuning parameters
    set_engine("ranger", # sets model to random forest using the ranger package
               importance = "permutation",
               # probability = TRUE,
               num.threads = n_cores) %>%  # computes individual random forests in parallel using number of cores in computer
    set_mode("regression")

  tune_workflow <- workflow() %>%
    add_recipe(def_recipe) %>%
    add_model(tune_spec)

  rf_param <- tune_workflow %>%
    extract_parameter_set_dials() %>%
    update(min_n = min_n(c(2, 100)))

  start_grid <- grid_space_filling(
    min_n(range = c(2, 100)), # number of data points required for split
    size = 50
  )

  set_metrics <- metric_set(yardstick::mae)

  doParallel::registerDoParallel()

  message("Starting tune_grid")
  rf_initial <- tune_workflow %>%
    tune_grid(resamples = cv_folds,
              grid = start_grid,
              metrics = set_metrics)

  best_params <- show_best(rf_initial, metric = "mae", n = 1)
  rf_results[["best_params"]] <- best_params

  min_n_plot <- rf_initial %>%
    collect_metrics() %>%
    filter(.metric == "mae") %>%
    mutate(min_n = factor(min_n)) %>%
    ggplot(aes(min_n, mean)) +
    geom_point() +
    labs(y = "Mean absolute error") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

  rf_results[["hyperparam_plot"]] <- min_n_plot


  ### Running the best model ##############################################################################################################################
  message("Fitting best model")
  final_rf_model <- rand_forest() %>%
    set_args(trees = 5000, min_n = best_params$min_n, mtry = num_antigens) %>% # set the tuning parameters
    set_engine("ranger", # sets model to random forest using the ranger package
               importance = "permutation",
               # probability = TRUE,
               num.threads = n_cores) %>%  # computes individual random forests in parallel using number of cores in computer
    set_mode("regression")

  est_inf_model <- workflow() %>%
    add_model(final_rf_model) %>%
    add_recipe(def_recipe)

  final_fit <- fit(est_inf_model, data = rf_training)
  rf_results[["final_fit"]] <- final_fit

  end_training <- Sys.time()

  rf_results[["var_imp"]] <- final_fit %>%
    extract_fit_parsnip() %>%
    vip::vi()

  message("Fitting prediction model")
  start_testing <- Sys.time()
  est_test_ind <- stats::predict(extract_fit_parsnip(final_fit)$fit, data = test_data, predict.all = TRUE)
  end_testing <- Sys.time()

  diagnostics <- list(training_time = end_training - start_training,
                      testing_time = end_testing - start_testing)

  rf_results[["predictions"]] <- est_test_ind
  rf_results[["diagnostics"]] <- diagnostics
  return(rf_results)
}


rf_classification <- function(rf_training, test_data, num_antigens) {
  rf_results <- list()
  ### Hyperparameter tuning ####################################################################################################################################
  start_training <- Sys.time()

  message("Starting hyperparameter tuning")
  cv_folds <- vfold_cv(rf_training, v = 10, repeats = 5, strata = sample_time)
  def_recipe <- recipe(sample_time ~ ., data = rf_training)

  tune_spec <- rand_forest() %>%
    set_args(trees = 1000, min_n = tune(), mtry = num_antigens) %>% # set the tuning parameters
    set_engine("ranger", # sets model to random forest using the ranger package
               importance = "permutation",
               # probability = TRUE,
               num.threads = n_cores) %>%  # computes individual random forests in parallel using number of cores in computer
    set_mode("classification")

  tune_workflow <- workflow() %>%
    add_recipe(def_recipe) %>%
    add_model(tune_spec)

  rf_param <- tune_workflow %>%
    extract_parameter_set_dials() %>%
    update(min_n = min_n(c(2, 100)))

  start_grid <- grid_space_filling(
    min_n(range = c(2, 100)), # number of data points required for split
    size = 50
  )

  set_metrics <- metric_set(roc_auc)

  doParallel::registerDoParallel()

  message("Starting tune_grid")
  rf_initial <- tune_workflow %>%
    tune_grid(resamples = cv_folds,
              grid = start_grid,
              metrics = set_metrics)

  best_params <- show_best(rf_initial, metric = "roc_auc", n = 1)
  rf_results[["best_params"]] <- best_params

  min_n_plot <- rf_initial %>%
    collect_metrics() %>%
    filter(.metric == "roc_auc") %>%
    mutate(min_n = factor(min_n)) %>%
    ggplot(aes(min_n, mean)) +
    geom_point() +
    labs(y = "ROC_AUC") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

  rf_results[["hyperparam_plot"]] <- min_n_plot


  ### Running the best model ##############################################################################################################################
  message("Fitting best model")
  final_rf_model <- rand_forest() %>%
    set_args(trees = 5000, min_n = best_params$min_n, mtry = num_antigens) %>% # set the tuning parameters
    set_engine("ranger", # sets model to random forest using the ranger package
               importance = "permutation",
               # probability = TRUE,
               num.threads = n_cores) %>%  # computes individual random forests in parallel using number of cores in computer
    set_mode("classification")

  est_inf_model <- workflow() %>%
    add_model(final_rf_model) %>%
    add_recipe(def_recipe)

  final_fit <- fit(est_inf_model, data = rf_training)
  rf_results[["final_fit"]] <- final_fit

  end_training <- Sys.time()

  rf_results[["var_imp"]] <- final_fit %>%
    extract_fit_parsnip() %>%
    vip::vi()

  message("Fitting prediction model")
  start_testing <- Sys.time()
  est_test_ind <- predict(final_fit, new_data = test_data)
  end_testing <- Sys.time()

  diagnostics <- list(training_time = end_training - start_training,
                      testing_time = end_testing - start_testing)

  rf_results[["predictions"]] <- est_test_ind
  rf_results[["diagnostics"]] <- diagnostics
  return(rf_results)
}

