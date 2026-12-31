library(survival)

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
cox_groups <- function(data, outcome, exposure, group_levels,
                       digits = 3, ref_ci = NA_real_) {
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
               HR = round(exp(beta), digits),
               CI_l = round(exp(beta - 1.96 * se), digits),
               CI_u = round(exp(beta + 1.96 * se), digits),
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

# Weekly activity pattern
activity_pattern <- do.call(rbind, lapply(outcomes, function(outcome) {
  x <- cox_groups(dat, outcome, 'PA_pattern',
                  c('Regular', 'Inactive', 'Weekend Warrior'), ref_ci = 1)
  x$exposure <- 'PA pattern'
  x
}))
activity_pattern <- save_panel(activity_pattern, 'weekly_activity_pattern')

# Circadian rhythm groups
rhythms <- list(c('CRAR_amp_cat', 'Amplitude'),
                c('CRAR_acr_cat', 'Acrophase'),
                c('CRAR_mes_cat', 'Mesor'))
rhythm_levels <- function(name) {
  if (name == 'CRAR_acr_cat') c('Advanced', 'Intermediate', 'Delayed')
  else c('High', 'Intermediate', 'Low')
}
rhythm_groups <- do.call(rbind, lapply(outcomes, function(outcome) {
  do.call(rbind, lapply(rhythms, function(spec) {
    x <- cox_groups(dat, outcome, spec[1], rhythm_levels(spec[1]), digits = 2)
    x$exposure <- spec[2]
    x
  }))
}))
rhythm_groups <- save_panel(rhythm_groups, 'circadian_rhythm_groups')

# Joint activity pattern and circadian rhythm groups
pa_binary <- ifelse(as.character(dat$PA_pattern) == 'Inactive',
                    'Inactive', 'Active')
for (spec in rhythms) {
  name <- paste0('joint_', spec[2])
  group_levels <- unlist(lapply(c('Active', 'Inactive'), function(pa)
    paste(pa, rhythm_levels(spec[1]), sep = '_')))
  dat[[name]] <- factor(paste(pa_binary, dat[[spec[1]]], sep = '_'),
                         levels = group_levels)
}
saveRDS(dat, 'results/ukb_analysis.rds', compress = 'xz')
activity_rhythm_joint <- do.call(rbind, lapply(outcomes, function(outcome) {
  do.call(rbind, lapply(rhythms, function(spec) {
    name <- paste0('joint_', spec[2])
    x <- cox_groups(dat, outcome, name, levels(dat[[name]]))
    x$exposure <- paste('PA pattern ×', spec[2])
    x
  }))
}))
activity_rhythm_joint <- save_panel(activity_rhythm_joint, 'activity_rhythm_joint')
