# ==============================================================================
# Compositional Cox Regression and Overall Likelihood Ratio Tests
# ==============================================================================
comp_labels <- c("SB_h", "LPA_h", "MVPA_h", "Sleep_h")
run_comp_model <- function(outcome, data) {
  time_var   <- paste0("time_",   outcome)
  status_var <- paste0("status_", outcome)
  
  needed <- c(time_var, status_var, comp_labels, covariates)
  sub <- data[, needed, drop = FALSE]
  sub <- sub[complete.cases(sub), ]
  
  n_ev <- sum(sub[[status_var]], na.rm = TRUE)
  cat("  Events:", n_ev, "\n")
  
  sub_imp <- impute_zeros(sub)
  if (is.null(sub_imp)) return(NULL)
  
  fit_full <- tryCatch(
    comp_model(
      type           = "cox",
      follow_up_time = time_var,
      event          = status_var,
      covariates     = covariates,
      comp_labels    = comp_labels,
      data           = sub_imp,
      rounded_zeroes = FALSE
    ),
    error = function(e) { cat("  comp_model Error:", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(fit_full)) return(NULL)
  
  p_overall <- tryCatch({
    fml_base <- as.formula(paste0(
      "Surv(", time_var, ", ", status_var, ") ~ ",
      paste(covariates, collapse = " + ")
    ))
    fit_base <- coxph(fml_base, data = sub_imp)
    lrt_stat <- 2 * (fit_full$loglik[2] - fit_base$loglik[2])
    1 - pchisq(lrt_stat, df = 3)
  }, error = function(e) {
    cat("  LRT Error:", conditionMessage(e), "\n")
    NA_real_
  })
  
  cat("  p_overall:", p_overall, "\n")
  
  list(
    fit       = fit_full,
    data      = sub_imp,
    n_event   = n_ev,
    p_overall = p_overall
  )
}
