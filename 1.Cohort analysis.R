# Cox proportional hazards regression analysis for air pollution–RA risk association ####
library(tidyverse)
library(purrr)
library(furrr)
library(parallel)
library(survival)
library(broom)
library(scales)

pollutants <- c("PM2.5", "PM10", "NO2", "NOx")

ap_cox_data <- follow_up_time %>% 
  inner_join(air_pollution, by = "eid") %>% 
  inner_join(covariates_with_missing, by = "eid")

run_pollutant_cox <-  function(pollutant_name, covariates, data){
  
  iqr_var <- paste0(pollutant_name, "_iqr")
  quartile_var <- paste0(pollutant_name, "_q")
  trend_var <- paste0(pollutant_name, "_trend")
  
  formula_iqr <- reformulate(
    termlabels = c(iqr_var, covariates),
    response = "Surv(time = follow_up_time, event = incident)"
  )
  formula_quartile <- reformulate(
    termlabels = c(quartile_var, covariates),
    response = "Surv(time = follow_up_time, event = incident)"
  )
  formula_trend <- reformulate(
    termlabels = c(trend_var, covariates),
    response = "Surv(time = follow_up_time, event = incident)"
  )
  
  model_iqr <- coxph(formula_iqr, data = data)
  model_quartile <- coxph(formula_quartile, data = data)
  model_trend <- coxph(formula_trend, data = data)
  
  return(list(iqr_model = model_iqr, 
              quartile_model = model_quartile, 
              trend_model = model_trend))
}


variables_model1 <- c("age", "sex", "ethnicity")

variables_model2 <- c("age", "sex", "ethnicity", "bmi", "assessment_center",
                      "education",  "employment", "household_income",
                      "smoking_status", "alcohol_status",
                      "IPAQ", "Diet_pattern")

options(future.globals.maxSize = 8 * 1024^3) 
plan(multisession, workers = 6)

ap_cox_results.model <- future_map(pollutants, function(current_pollutant) {
  run_pollutant_cox(
    pollutant_name = current_pollutant,
    covariates = variables_model1,
    data = ap_cox_data
  )
}, .progress = TRUE 
)

APS_cox_results.model <- coxph(
  formula = reformulate(
    termlabels = c("APS_iqr", variables_model1),
    response   = "Surv(time = follow_up_time, event = incident)"
  ), 
  data = ap_cox_data
)

## Subgroup analysis ####
subgroup_vars <- c("age", "sex", "bmi", "smoking_status", "alcohol_status", "education")

pollutants <- c("PM2.5", "PM10", "NO2", "NOx", "APS")

run_one_pollutant_subgroup <- function(data, pollutant_name, var_subgroup, covariates) {
  
  dat_sub <- make_subgroup_data(data, var_subgroup)
  
  expo <- paste0(pollutant_name, "_iqr")
  
  fml <- reformulate(
    termlabels = expo,
    response = "Surv(time = follow_up_time, event = incident)"
  )
  
  covs <- covariates[!covariates %in% var_subgroup]
  
  res <- TableSubgroupMultiCox(
    formula = fml,
    var_subgroups = var_subgroup,
    var_cov = covs,
    data = dat_sub,
    line = TRUE
  )
  
  event_count <- get_event_count(data = dat_sub, var_subgroup = var_subgroup)
  
  res <- res %>%
    slice(-2) %>% 
    left_join(event_count, by = "Variable") %>% 
    mutate(
      pollutant = pollutant_name,
      subgroup_var = var_subgroup,
      .before = 1
    )

  res
}

options(future.globals.maxSize = 8 * 1024^3) 
plan(multisession, workers = 6)

ap_cox_subgroup_res_list <- map(pollutants, function(current_pollutant) {
  
  df <- future_map_dfr(subgroup_vars, function(current_subgroup) {
    run_one_pollutant_subgroup(
      data = ap_cox_data,
      pollutant_name = current_pollutant,
      var_subgroup = current_subgroup,
      covariates = variables_model2
    )
  }, .progress = TRUE)
  
  df
})

names(ap_cox_subgroup_res_list) <- pollutants
plan(sequential)

## Interation analysis ####
run_one_pollutant_interaction <- function(data, pollutant_name, var_subgroup, covariates) {

  dat_sub <- make_subgroup_data(data, var_subgroup)
  
  # additive interaction
  pollutant_q <- paste0(pollutant_name, "_q")
  
  dat_sub_q4 <- dat_sub %>% 
    filter(
      .data[[pollutant_q]] %in% c("Q1", "Q4")
    ) %>% 
    mutate(
      !!pollutant_q := factor(
        .data[[pollutant_q]], levels = c("Q1", "Q4")
      )
    )
    
  covariates <- covariates[!covariates %in% var_subgroup]
  
  formula <- reformulate(
    termlabels = c(paste0(pollutant_q, "*", var_subgroup), covariates),
    response = "Surv(time = follow_up_time, event = incident)"
  )
  
  model_q4 <- coxph(formula = formula, data = dat_sub_q4)
  model_q23 <- coxph(formula = formula, data = dat_sub_q23)
  
  interaction_object_q4 <- interactionR(
    model = model_q4, exposure_names = c(pollutant_q, var_subgroup),
    ci.type = "delta", ci.level = 0.95, em = FALSE, recode = FALSE
  )
  
  interaction_res_q4 <- interaction_object_q4$dframe %>% 
    filter(Measures %in% c("Multiplicative scale", "RERI", "AP")) %>% 
    mutate(
      pollutant = pollutant_name,
      pollutant_level = "Q4/Q1",
      subgroup_var = var_subgroup,
      .before = 1
    )
  
  # multiplicative interaction
  pollutant_iqr <- paste0(pollutant_name, "_iqr")

    covariates <- covariates[!covariates %in% var_subgroup]
  
  formula <- reformulate(
    termlabels = c(paste0(pollutant_iqr, "*", var_subgroup), covariates),
    response = "Surv(time = follow_up_time, event = incident)"
  )
  
  model_iqr <- coxph(formula = formula, data = dat_sub)
  
  interaction_term <- names(model_iqr$coefficients)[grepl(pollutant_iqr, names(model_iqr$coefficients)) & 
                                                      grepl(var_subgroup, names(model_iqr$coefficients))]

  model_summary <- summary(model_iqr)
  
  coeff <- model_summary$coefficients[interaction_term, , drop = FALSE]
  conf <- model_summary$conf.int[interaction_term, , drop = FALSE]

  interaction_res_iqr <- tibble(
    pollutant = pollutant_name,
    pollutant_level = "IQR",
    subgroup_var = var_subgroup,
    Measures = "Multiplicative scale",
    Estimates = coeff[, "exp(coef)"],
    CI.ll = conf[, "lower .95"],
    CI.ul = conf[, "upper .95"],
    p = coeff[, "Pr(>|z|)"],
    row.names = NULL
  )
  
  interaction_res <- bind_rows(interaction_res_q4, 
                               interaction_res_iqr)
}

options(future.globals.maxSize = 8 * 1024^3) 
plan(multisession, workers = 6)

ap_cox_interaction_res_list <- map(pollutants, function(current_pollutant) {
  
  df <- future_map_dfr(subgroup_vars, function(current_subgroup) {
    run_one_pollutant_interaction(
      data = ap_cox_data,
      pollutant_name = current_pollutant,
      var_subgroup = current_subgroup,
      covariates = variables_model2
    )
  }, .progress = TRUE)
  
  df
})

names(ap_cox_interaction_res_list) <- pollutants
plan(sequential)


# Multiple linear regression analysis for proteome–air pollution association ####
pollutants <- c("PM2.5", "PM10", "NO2", "NOx", "APS")

run_ap_proteome_regression <- function(protein_name, pollutant_name, covariates, data) {
  
  pollutant_name <- paste0(pollutant_name, "_iqr")
  
  formula <- reformulate(
    termlabels =  c(pollutant_name, covariates), 
    response = protein_name
  )
  
  model <- lm(formula, data = data, na.action = na.omit)
  
  result <- broom::tidy(model) %>%
    filter(term == pollutant_name) %>%
    mutate(
      protein = protein_name,
      pollutant = pollutant_name
    )
  
  return(result)
}

options(future.globals.maxSize = 10 * 1024^3) 
plan(multisession, workers = 10)

ap_proteome_regression_res <- map_dfr(pollutants, function(current_pollutant) {

  results_for_pollutant <- future_map_dfr(proteins, function(current_protein) {
    tryCatch({
      run_ap_proteome_regression(
        protein_name = current_protein,
        pollutant_name = current_pollutant,
        covariates = variables_model2, 
        data = ap_proteome_data_regression
      )
    }, error = function(e) {
      tibble(
        term = current_pollutant,
        protein = current_protein,
        pollutant = current_pollutant,
        error_message = as.character(e$message)
      )
    })
  }, .progress = TRUE)
  
  return(results_for_pollutant)
})


ap_proteome_regression_res <- ap_proteome_regression_res %>%
  select(-any_of("error_message")) %>%
  left_join(protein_assay, by = "protein") %>% 
  select(pollutant, protein, Assay, estimate, std.error, statistic, p.value)


ap_proteome_regression_sig <- ap_proteome_regression_res %>% 
  mutate(pollutant = str_remove_all(pollutant, "_iqr")) %>% 
  filter(Assay %in% assay_below_lod) %>% 
  group_by(pollutant) %>%
  mutate(p.fdr = p.adjust(p.value, method = "fdr")) %>%
  ungroup() %>% 
  filter(p.fdr < 0.05)

# Cox proportional hazards regression analysis for proteome–RA risk association ####

run_proteome_cox <- function(protein_name, covariates, data) {
  
  formula <- reformulate(
    termlabels = c(protein_name, covariates), 
    response = "Surv(time = follow_up_time, event = incident)"
  )
  model <-coxph(formula, data = data)
  model_summary <- summary(model)
  protein_coeffs <- model_summary$coefficients[protein_name, , drop = FALSE]
  protein_confint <- model_summary$conf.int[protein_name, , drop = FALSE]
  
  protein_results_df <- data.frame(
    protein = protein_name,
    n = model_summary$n, 
    n_case = model_summary$nevent,
    HR = protein_coeffs[, "exp(coef)"],
    lower_ci = protein_confint[, "lower .95"],
    upper_ci = protein_confint[, "upper .95"],    
    p_value = protein_coeffs[, "Pr(>|z|)"]
  )
  
  return(protein_results_df)
}

options(future.globals.maxSize = 8 * 1024^3) 
plan(multisession, workers = 6)

proteome_cox_res <- future_map_dfr(seq_along(protein_names), function(i) {
  current_protein <- protein_names[i]
  
  tryCatch({
    run_proteome_cox(
      protein_name = current_protein,
      covariates = variables, 
      data = proteome_cox_data
    )
  }, error = function(e) {
    tibble(
      protein = current_protein,
      n = NA,
      n_case = NA,
      HR = NA,
      lower_ci = NA,
      upper_ci = NA,
      p_value = NA,
      error_message = as.character(e$message)
    )
  })
}, 
.progress = TRUE
)

## Subgroup analysis of sex ####
proteome_cox_data_female <- proteome_cox_data %>% 
  filter(sex == "Female")

proteome_cox_data_male <- proteome_cox_data %>% 
  filter(sex == "Male")

options(future.globals.maxSize = 8 * 1024^3) 
plan(multisession, workers = 6)

proteome_cox_res_female <- future_map_dfr(seq_along(protein_names), function(i) {
  current_protein <- protein_names[i]
  
  tryCatch({
    run_proteome_cox(
      protein_name = current_protein,
      covariates = variables, 
      data = proteome_cox_data_female
    )
  }, error = function(e) {
    tibble(
      protein = current_protein,
      n = NA,
      n_case = NA,
      HR = NA,
      lower_ci = NA,
      upper_ci = NA,
      p_value = NA,
      error_message = as.character(e$message)
    )
  })
}, 
.progress = TRUE
)

proteome_cox_res_male <- future_map_dfr(seq_along(protein_names), function(i) {
  current_protein <- protein_names[i]
  
  tryCatch({
    run_proteome_cox(
      protein_name = current_protein,
      covariates = variables, 
      data = proteome_cox_data_male
    )
  }, error = function(e) {
    tibble(
      protein = current_protein,
      n = NA,
      n_case = NA,
      HR = NA,
      lower_ci = NA,
      upper_ci = NA,
      p_value = NA,
      error_message = as.character(e$message)
    )
  })
}, 
.progress = TRUE
)

## Subgroup analysis of PRS ####
proteome_cox_data_low_prs <- proteome_cox_data %>% 
  filter(eid %in% (PRS %>% filter(group == "low") %>% pull(eid)))

proteome_cox_data_high_prs <- proteome_cox_data %>% 
  filter(eid %in% (PRS %>% filter(group == "high") %>% pull(eid)))

options(future.globals.maxSize = 8 * 1024^3) 
plan(multisession, workers = 6)

proteome_cox_res_low_prs <- future_map_dfr(seq_along(protein_names), function(i) {
  current_protein <- protein_names[i]
  
  tryCatch({
    run_proteome_cox(
      protein_name = current_protein,
      covariates = variables, 
      data = proteome_cox_data_low_prs
    )
  }, error = function(e) {
    tibble(
      protein = current_protein,
      n = NA,
      n_case = NA,
      HR = NA,
      lower_ci = NA,
      upper_ci = NA,
      p_value = NA,
      error_message = as.character(e$message)
    )
  })
}, 
.progress = TRUE
)

proteome_cox_res_high_prs <- future_map_dfr(seq_along(protein_names), function(i) {
  current_protein <- protein_names[i]
  
  tryCatch({
    run_proteome_cox(
      protein_name = current_protein,
      covariates = variables, 
      data = proteome_cox_data_high_prs
    )
  }, error = function(e) {
    tibble(
      protein = current_protein,
      n = NA,
      n_case = NA,
      HR = NA,
      lower_ci = NA,
      upper_ci = NA,
      p_value = NA,
      error_message = as.character(e$message)
    )
  })
}, 
.progress = TRUE
)

