out_dir <- "results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Activity, inflammation and asthma models
dat <- readRDS('data/nhanes_analysis.rds')
markers <- c('log_SII', 'log_SIRI', 'log_NLR', 'log_LMR', 'log_PLR')
cov_min <- c('age', 'sex_f', 'race_f')
cov_full <- c(cov_min, 'education_f', 'pir', 'bmi', 'smoking_f')

fdr_by_outcome <- function(x) {
  x$FDR <- ave(x$P, x$outcome, FUN = function(p) p.adjust(p, 'BH'))
  x
}

# Activity groups and inflammatory markers
extract_lm <- function(marker, group, label) {
  fit <- lm(reformulate(c(group, cov_full), response = marker), data = dat)
  term <- paste0(group, 'High')
  co <- summary(fit)$coefficients[term, ]
  ci <- confint.default(fit, parm = term)
  rbind(
    data.frame(outcome = marker, exposure = label, level = 'Low',
               beta = 0, CI_l = 0, CI_u = 0, P = NA_real_, n = nrow(dat)),
    data.frame(outcome = marker, exposure = label, level = 'High',
               beta = unname(co['Estimate']), CI_l = ci[1], CI_u = ci[2],
               P = unname(co['Pr(>|t|)']), n = nrow(dat))
  )
}
for (spec in list(c('average_daily_mims_group', 'Average daily MIMS'),
                  c('peak30_mims_group', 'Peak-30 MIMS'))) {
  x <- do.call(rbind, lapply(markers, extract_lm,
                            group = spec[1], label = spec[2]))
  x <- fdr_by_outcome(x)
  x <- x[, c('outcome', 'exposure', 'level', 'beta', 'CI_l', 'CI_u',
             'P', 'n', 'FDR')]
  panel <- if (spec[1] == 'average_daily_mims_group') 'nhanes_daily_mims_inflammation' else 'nhanes_peak30_mims_inflammation'
  write.csv(x, file.path('results', paste0(panel, '_results.csv')),
            row.names = FALSE, na = '')
}

# Activity groups and current asthma
model_covariates <- list(
  'Model 0: unadjusted' = character(),
  'Model 1: age + sex + race' = cov_min,
  'Model 2: full adjusted' = cov_full
)
asthma <- list()
for (spec in list(c('average_daily_mims_group', 'Average daily MIMS'),
                  c('peak30_mims_group', 'Peak-30 MIMS'))) {
  group <- spec[1]
  cases <- tapply(dat$current_asthma == 1, dat[[group]], sum)
  for (model in names(model_covariates)) {
    fit <- glm(reformulate(c(group, model_covariates[[model]]),
                           response = 'current_asthma'),
               data = dat, family = binomial())
    term <- paste0(group, 'High')
    co <- summary(fit)$coefficients[term, ]
    ci <- confint.default(fit, parm = term)
    asthma[[length(asthma) + 1L]] <- rbind(
      data.frame(outcome = 'Current asthma', exposure = spec[2], model = model,
                 level = 'Low', OR = 1, CI_l = 1, CI_u = 1,
                 P = NA_real_, cases = unname(cases['Low'])),
      data.frame(outcome = 'Current asthma', exposure = spec[2], model = model,
                 level = 'High', OR = exp(unname(co['Estimate'])),
                 CI_l = exp(ci[1]), CI_u = exp(ci[2]),
                 P = unname(co['Pr(>|z|)']), cases = unname(cases['High']))
    )
  }
}
asthma_results <- fdr_by_outcome(do.call(rbind, asthma))
write.csv(asthma_results, 'results/nhanes_activity_current_asthma_results.csv', row.names = FALSE, na = '')

write.csv(data.frame(
  metric = c('average_daily_mims', 'peak30_mims'),
  median = c(median(dat$average_daily_mims), median(dat$peak30_mims)),
  n = nrow(dat)), 'results/nhanes_group_cutpoints.csv', row.names = FALSE)
