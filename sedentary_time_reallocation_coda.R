library(survival)
library(ggplot2)
library(epicoda)
library(zCompositions)

dat <- readRDS('results/ukb_analysis.rds')
outcomes <- c('composite_5disease', 'J30', 'J45', 'L50', 'H10', 'K52')
parts <- c('SB_h', 'LPA_h', 'MVPA_h', 'Sleep_h')
covariates <- c('age', 'sex', 'ethnicity', 'TDI', 'education_cat', 'BMI',
                'smoking', 'alcohol_cat', 'wear_season', 'assessment_center',
                'diet_quality', 'NO2')
categorical_covariates <- c('sex', 'ethnicity', 'education_cat', 'smoking',
                            'alcohol_cat', 'wear_season', 'assessment_center',
                            'diet_quality')
dat[categorical_covariates] <- lapply(dat[categorical_covariates], as.character)

# CoDA model with zero replacement
fit_coda <- function(outcome) {
  time <- paste0('time_', outcome)
  status <- paste0('status_', outcome)
  prevalent <- paste0('prevalent_', outcome)
  fields <- c(time, status, parts, covariates)
  d <- dat[dat[[prevalent]] == 0, ]
  d <- d[complete.cases(d[fields]), fields]
  if (sum(d[[status]] == 1) < 50) return(NULL)

  limit <- min(sapply(parts, function(name) {
    x <- d[[name]]
    min(x[x > 0], na.rm = TRUE)
  }))
  d[parts] <- zCompositions::lrEM(
    d[parts], label = 0, dl = rep(limit, length(parts)))

  model <- epicoda::comp_model(
    type = 'cox', follow_up_time = time, event = status,
    covariates = covariates, comp_labels = parts,
    data = d, rounded_zeroes = FALSE)
  baseline <- coxph(reformulate(covariates,
                                response = sprintf('Surv(%s, %s)', time, status)),
                    data = d)
  p_overall <- 1 - pchisq(2 * (model$loglik[2] - baseline$loglik[2]), df = 3)

  # Transfer curves and confidence limits
  curves <- lapply(c('MVPA_h', 'LPA_h', 'Sleep_h'), function(to) {
    p <- epicoda::plot_transfers(
      from_part = 'SB_h', to_part = to, model = model,
      comp_labels = parts, units = 'hr/day',
      xllimit = 0, xulimit = 1, terms = TRUE)
    layers <- ggplot_build(p)$data
    data.frame(x_hr = layers[[2]]$x,
               x_min = layers[[2]]$x * 60,
               HR = layers[[2]]$y,
               CI_l = layers[[1]]$ymin,
               CI_u = layers[[1]]$ymax,
               replacement = paste('SB ->', sub('_h$', '', to)))
  })
  x <- do.call(rbind, curves)
  x <- x[!is.na(x$x_min) & x$x_min >= 0 & x$x_min <= 60, ]
  x$outcome <- outcome
  x$p_overall <- p_overall
  x$n_event <- sum(d[[status]] == 1)
  x$replacement <- factor(x$replacement,
                          levels = c('SB -> MVPA', 'SB -> LPA', 'SB -> Sleep'))
  x
}

# Overall sedentary-time reallocation estimates
overall <- do.call(rbind, lapply(outcomes, fit_coda))
saveRDS(overall, 'results/coda_overall_plotdata_5disease_composite.rds')
write.csv(overall, 'results/sedentary_reallocation_overall.csv', row.names = FALSE)
