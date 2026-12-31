library(dplyr)
library(survival)

dat_qc <- read.csv("data/score.csv")

# 1. Joint exposure groups
outcome_label <- "J45 Asthma"

prs_levels <- c("Low", "Intermediate", "High")
health_levels <- c("Favourable", "Intermediate", "Unfavourable")

joint_layout <- expand.grid(
  PRS_group = prs_levels,
  MSR_group = health_levels,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
) %>%
  mutate(
    joint = paste(PRS_group, MSR_group, sep = " + ")
  )

joint_levels <- joint_layout$joint
joint_ref <- "Low + Favourable"

dat_j45 <- dat_qc %>%
  filter(
    prevalent_J45 == 0,
    PRS_group %in% prs_levels,
    MSR_group %in% health_levels
  ) %>%
  mutate(
    joint = factor(
      paste(PRS_group, MSR_group, sep = " + "),
      levels = joint_levels
    )
  )

# 2. Joint Cox proportional hazards regression
model <- Surv(time_J45, status_J45 == 1) ~
  joint + age + sex + ethnicity + TDI + education_cat +
  BMI + smoking + alcohol_cat + wear_season +
  assessment_center + diet_quality + NO2

model_data <- na.omit(dat_j45[all.vars(model)])

stopifnot(all(table(model_data$joint) > 0))

fit_joint <- coxph(model, data = model_data)

coefs <- summary(fit_joint)$coefficients
coefs <- coefs[paste0("joint", joint_levels[-1]), , drop = FALSE]

beta <- c(0, coefs[, "coef"])
se <- c(NA_real_, coefs[, "se(coef)"])

event_counts <- dat_j45 %>%
  group_by(joint) %>%
  summarise(
    Event = sum(status_J45 == 1, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

joint_results <- joint_layout %>%
  left_join(event_counts, by = "joint") %>%
  mutate(
    outcome = outcome_label,
    is_ref = joint == joint_ref,
    HR = exp(beta),
    CI_l = exp(beta - 1.96 * se),
    CI_u = exp(beta + 1.96 * se),
    P = c(NA_real_, coefs[, "Pr(>|z|)"])
  ) %>%
  select(
    outcome, PRS_group, MSR_group,
    joint, is_ref, HR, CI_l, CI_u, P, Event, N
  )

# 3. Adjusted cumulative incidence
groups4 <- c(
  "Low + Favourable",
  "Low + Unfavourable",
  "High + Favourable",
  "High + Unfavourable"
)

dat4 <- dat_j45 %>%
  filter(joint %in% groups4) %>%
  mutate(
    joint = factor(joint, levels = groups4)
  )

fit_curve <- coxph(model, data = dat4, na.action = na.omit)

representative_value <- function(x) {
  if (is.numeric(x)) {
    return(mean(x, na.rm = TRUE))
  }
  
  values <- table(x)
  x[match(names(values)[which.max(values)], as.character(x))]
}

covariates <- setdiff(
  all.vars(model),
  c("time_J45", "status_J45", "joint")
)

profile <- dat4 %>%
  summarise(
    across(all_of(covariates), representative_value)
  )

curve_results <- bind_rows(lapply(groups4, function(g) {
  
  newdata <- profile %>%
    mutate(joint = factor(g, levels = groups4))
  
  sf <- survfit(
    fit_curve,
    newdata = newdata,
    se.fit = TRUE,
    conf.int = 0.95,
    conf.type = "log"
  )
  
  data.frame(
    outcome = outcome_label,
    joint = g,
    time = sf$time,
    cum_inc = 100 * (1 - sf$surv),
    ci_lower = 100 * (1 - sf$upper),
    ci_upper = 100 * (1 - sf$lower)
  )
})) %>%
  left_join(joint_layout, by = "joint") %>%
  select(
    outcome, PRS_group, MSR_group,
    joint, time, cum_inc, ci_lower, ci_upper
  )

# 4. Save results
dir.create("results", showWarnings = FALSE)

write.csv(
  joint_results,
  "results/PRS_MSR_J45_joint_cox.csv",
  row.names = FALSE
)

write.csv(
  curve_results,
  "results/PRS_MSR_J45_cumulative_incidence.csv",
  row.names = FALSE
)
