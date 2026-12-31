library(dplyr)
library(survival)

data <- read.csv("data/score.csv")

# 1. MSR score
score_item <- function(x, zero, positive, weight = 1) {
  case_when(
    x == zero ~ 0,
    x %in% positive ~ weight,
    TRUE ~ NA_real_
  )
}

msr_levels <- c("Favourable", "Intermediate", "Unfavourable")

data <- data %>%
  mutate(
    MSR_score =
      score_item(PA_pattern, "Inactive", c("Weekend Warrior", "Regular")) +
      score_item(sleep_group, "Short(<6h)", c("Normal(6-8h)", "Long(>8h)")) +
      score_item(TotalPA_group, "Low", "High") +
      score_item(CRAR_amp_cat, "Low", c("Intermediate", "High"), 0.5) +
      score_item(CRAR_acr_cat, "Delayed", c("Intermediate", "Advanced"), 0.5),
    
    MSR_group = factor(
      case_when(
        MSR_score <= 1 ~ "Unfavourable",
        MSR_score >= 4 ~ "Favourable",
        !is.na(MSR_score) ~ "Intermediate"
      ),
      levels = msr_levels
    )
  )

# 2. Outcomes and covariates

outcome_labels <- c(
  J30 = "J30 Vasomotor and allergic rhinitis",
  J45 = "J45 Asthma",
  L50 = "L50 Urticaria",
  H10 = "H10 Conjunctivitis",
  K52 = "K52 Non-infective gastro-enteritis and colitis",
  composite_5disease = "Allergic disease(composite)"
)
outcomes <- names(outcome_labels)

model <- Surv(follow_up, event) ~
  MSR_group + age + sex + ethnicity + TDI +
  education_cat + BMI + smoking + alcohol_cat +
  wear_season + assessment_center + diet_quality + NO2

# 3. Cox proportional hazards regression
fit_cox <- function(outcome, lag_years = NULL) {
  
  d <- data %>%
    filter(.data[[paste0("prevalent_", outcome)]] == 0) %>%
    mutate(
      follow_up = .data[[paste0("time_", outcome)]],
      event = .data[[paste0("status_", outcome)]] == 1
    ) %>%
    select(all_of(all.vars(model))) %>%
    na.omit()
  
  stopifnot(is.numeric(d$follow_up))
  
  if (!is.null(lag_years)) {
    d <- d[d$follow_up > lag_years, ]
    d$follow_up <- d$follow_up - lag_years
  }
  
  stopifnot(
    all(table(d$MSR_group) > 0),
    any(d$event)
  )
  
  fit <- coxph(model, data = d, na.action = na.fail)
  
  terms_x <- paste0("MSR_group", msr_levels)
  coefs <- summary(fit)$coefficients[terms_x[-1], , drop = FALSE]
  
  beta <- c(0, coefs[, "coef"])
  se <- c(NA_real_, coefs[, "se(coef)"])
  
  counts <- d %>%
    group_by(group_level = MSR_group) %>%
    summarise(
      n_event = sum(event),
      n_total = n(),
      .groups = "drop"
    ) %>%
    arrange(group_level)
  
  stopifnot(
    sum(counts$n_total) == fit$n,
    sum(counts$n_event) == fit$nevent
  )
  
  counts %>%
    transmute(
      outcome = unname(outcome_labels[.env$outcome]),
      exposure = "MSR_group",
      Characteristics = terms_x,
      HR = round(exp(beta), 4),
      CI_l = round(exp(beta - 1.96 * se), 4),
      CI_u = round(exp(beta + 1.96 * se), 4),
      CI = if_else(
        group_level == "Favourable",
        "Reference",
        paste0(CI_l, "-", CI_u)
      ),
      P = round(c(NA_real_, coefs[, "Pr(>|z|)"]), 4),
      group_level,
      n_event,
      n_total
    )
}

# 4. Main and sensitivity analyses
run_cox <- function(lag_years = NULL) {
  
  results <- lapply(outcomes, function(y) {
    tryCatch(
      fit_cox(y, lag_years),
      error = function(e) {
        warning(y, ": ", conditionMessage(e), call. = FALSE)
        NULL
      }
    )
  })
  
  if (all(vapply(results, is.null, logical(1)))) {
    stop("No models fitted.")
  }
  
  bind_rows(results)
}

results_all <- run_cox()
results_all_lag2 <- run_cox(lag_years = 2)

# 5. Save results
dir.create("results", showWarnings = FALSE)

write.csv(
  results_all,
  "results/MSR_cox_main.csv",
  row.names = FALSE
)

write.csv(
  results_all_lag2,
  "results/MSR_cox_lag2.csv",
  row.names = FALSE
)
