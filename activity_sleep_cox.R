library(survival)
library(rms)
library(dplyr)

dat <- readRDS('results/ukb_analysis.rds')
outcomes <- c('composite_5disease', 'J30', 'J45', 'L50', 'H10', 'K52')
outcome_names <- c(
  composite_5disease = 'Allergic disease (composite)',
  J30 = 'Vasomotor and allergic rhinitis', J45 = 'Asthma',
  L50 = 'Urticaria', H10 = 'Conjunctivitis',
  K52 = 'Non-infective gastroenteritis and colitis'
)
covariates <- c('age', 'sex', 'ethnicity', 'TDI', 'education_cat', 'BMI',
                'smoking', 'alcohol_cat', 'wear_season', 'assessment_center',
                'diet_quality', 'NO2')

# Outcome-specific Cox models exclude prevalent cases
cox_groups <- function(data, outcome, exposure, group_levels, ref_ci = NA_real_) {
  time <- paste0('time_', outcome)
  status <- paste0('status_', outcome)
  prevalent <- paste0('prevalent_', outcome)
  fields <- c(time, status, exposure, covariates)
  d <- data[data[[prevalent]] == 0 & complete.cases(data[fields]), ]
  d[[exposure]] <- factor(as.character(d[[exposure]]), levels = group_levels)
  fit <- coxph(reformulate(c(exposure, covariates),
                           response = sprintf('Surv(%s, %s == 1)', time, status)),
               data = d)
  co <- summary(fit)$coefficients
  events <- tapply(d[[status]] == 1, d[[exposure]], sum)
  do.call(rbind, lapply(group_levels, function(level) {
    if (level == group_levels[1]) {
      return(data.frame(outcome, exposure, level, HR = 1, CI_l = ref_ci,
                        CI_u = ref_ci, P = NA_real_, event = unname(events[level])))
    }
    term <- paste0(exposure, level)
    beta <- co[term, 'coef']
    se <- co[term, 'se(coef)']
    data.frame(outcome, exposure, level,
               HR = round(exp(beta), 3),
               CI_l = round(exp(beta - 1.96 * se), 3),
               CI_u = round(exp(beta + 1.96 * se), 3),
               P = co[term, 'Pr(>|z|)'],
               event = unname(events[level]))
  }))
}

save_panel <- function(x, panel) {
  # BH correction within each outcome and analysis
  x$outcome <- unname(outcome_names[x$outcome])
  x$FDR <- ave(x$P, x$outcome, FUN = function(p) p.adjust(p, 'BH'))
  write.csv(x, file.path('results', paste0(panel, '_results.csv')),
            row.names = FALSE, na = '')
  invisible(x)
}

# Activity and sleep duration groups
single <- list(c('MVPA_group', 'MVPA'), c('LPA_group', 'LPA'),
               c('TotalPA_group', 'Total PA'),
               c('sleep_group', 'Sleep duration'))
activity_sleep_single <- do.call(rbind, lapply(outcomes, function(outcome) {
  do.call(rbind, lapply(single, function(spec) {
    levels <- if (spec[1] == 'sleep_group')
      c('Normal(6-8h)', 'Long(>8h)', 'Short(<6h)') else c('High', 'Low')
    x <- cox_groups(dat, outcome, spec[1], levels, ref_ci = 1)
    x$exposure <- spec[2]
    x
  }))
}))
activity_sleep_single <- save_panel(activity_sleep_single, 'activity_sleep_single')

# Joint activity and sleep duration groups
sleep_levels <- c('Normal(6-8h)', 'Short(<6h)', 'Long(>8h)')
joint_levels <- unlist(lapply(c('High', 'Low'), function(pa)
  paste(pa, sleep_levels, sep = '_')))
joint <- list(c('TotalPA_group', 'Total PA'), c('MVPA_group', 'MVPA'),
              c('LPA_group', 'LPA'))
for (spec in joint) {
  name <- paste0('joint_', spec[1])
  dat[[name]] <- factor(paste(dat[[spec[1]]], dat$sleep_group, sep = '_'),
                         levels = joint_levels)
}
saveRDS(dat, 'results/ukb_analysis.rds', compress = 'xz')
activity_sleep_joint <- do.call(rbind, lapply(outcomes, function(outcome) {
  do.call(rbind, lapply(joint, function(spec) {
    x <- cox_groups(dat, outcome, paste0('joint_', spec[1]), joint_levels)
    x$exposure <- paste(spec[2], '× sleep duration')
    pa <- sub('_.*', '', x$level)
    sleep <- sub('^[^_]+_', '', x$level)
    sleep <- c('Normal(6-8h)' = 'Normal', 'Short(<6h)' = 'Short',
               'Long(>8h)' = 'Long')[sleep]
    x$level <- paste(pa, spec[2], '+', sleep, 'sleep')
    x
  }))
}))
activity_sleep_joint <- save_panel(activity_sleep_joint, 'activity_sleep_joint')

# Continuous activity and sleep dose-response models
exposures <- c(
  MVPA_min_week = 'MVPA (min/week)',
  LPA_min_week = 'LPA (min/week)',
  Total_PA = 'Total PA (mg)',
  sleep_h_day = 'Sleep duration (h/day)'
)
covariates <- c('age', 'sex', 'ethnicity', 'TDI', 'education_cat', 'BMI',
                'smoking', 'alcohol_cat', 'wear_season', 'assessment_center',
                'diet_quality', 'NO2')

fit_rcs <- function(outcome, exposure) {
  time <- paste0('time_', outcome)
  status <- paste0('status_', outcome)
  prevalent <- paste0('prevalent_', outcome)
  fields <- c(time, status, exposure, covariates)
  d <- dat[dat[[prevalent]] == 0 & complete.cases(dat[fields]), fields]

  dd <<- datadist(d)
  dd$limits['Adjust to', exposure] <<- median(dat[[exposure]], na.rm = TRUE)
  options(datadist = 'dd')
  formula <- as.formula(paste0(
    'Surv(', time, ', ', status, ') ~ rcs(', exposure, ', 3) + ',
    paste(covariates, collapse = ' + ')
  ))
  fit <- cph(formula, data = d, x = TRUE, y = TRUE)
  a <- anova(fit)
  overall <- a[which(trimws(rownames(a)) == exposure)[1], 'P']
  nonlinear <- a[grep('Nonlinear', rownames(a))[1], 'P']

  pred <- as.data.frame(do.call(Predict, list(
    fit, as.name(exposure), ref.zero = TRUE, fun = exp
  )))
  names(pred)[1] <- 'x'
  limits <- quantile(d[[exposure]], c(0.01, 0.99))
  pred <- pred[pred$x >= limits[1] & pred$x <= limits[2],
               c('x', 'yhat', 'lower', 'upper')]
  pred$outcome <- outcome
  pred$exposure <- exposure
  pred$P_overall <- overall
  pred$P_nonlinear <- nonlinear
  pred$n_event <- sum(d[[status]] == 1)
  pred
}

# Continuous activity and sleep exposures across the six outcomes
curves <- setNames(lapply(outcomes, function(outcome) {
  setNames(lapply(names(exposures), function(exposure)
    fit_rcs(outcome, exposure)), names(exposures))
}), outcomes)
saveRDS(curves, 'results/activity_sleep_rcs_plotdata.rds')

p_values <- bind_rows(lapply(outcomes, function(outcome) {
  bind_rows(lapply(names(exposures), function(exposure) {
    x <- curves[[outcome]][[exposure]]
    data.frame(outcome = unname(outcome_names[outcome]),
               exposure = unname(exposures[exposure]),
               P_overall = x$P_overall[1],
               P_nonlinear = x$P_nonlinear[1],
               n_event = x$n_event[1])
  }))
}))
p_values <- p_values %>%
  group_by(outcome) %>%
  mutate(P_overall_FDR = p.adjust(P_overall, 'BH'),
         P_nonlinear_FDR = p.adjust(P_nonlinear, 'BH')) %>%
  ungroup()
write.csv(p_values, 'results/activity_sleep_rcs_p_values.csv', row.names = FALSE)
