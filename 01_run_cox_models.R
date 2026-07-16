# ==============================================================================
# Cox Proportional Hazards Models for Epidemiological Exposures
# ==============================================================================


cox_model <- function(x, outcome, data) {
  data <- get_incident_data(data, outcome)
  
  time_var   <- paste0("time_",   outcome)
  status_var <- paste0("status_", outcome)
  
  fml <- as.formula(paste0(
    "Surv(", time_var, ", ", status_var, " == 1) ~ ",
    x, " + ", cov_full
  ))
  
  tryCatch({
    fit  <- coxph(fml, data = data)
    s    <- summary(fit)
    n    <- length(grep(paste0("^", x), names(coef(fit))))
    HR   <- round(exp(coef(fit)), 3)[1:n]
    SE   <- s$coefficients[, 3][1:n]
    CI_u <- round(exp(coef(fit) + 1.96 * SE), 3)[1:n]
    data.frame(
      outcome         = outcome,
      exposure        = x,
      Characteristics = names(coef(fit))[1:n],
      HR              = HR,
      CI              = paste0(CI_l, "-", CI_u),
      P               = round(s$coefficients[, 5][1:n], 4),
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    cat("Error:", outcome, "~", x, ":", conditionMessage(e), "\n")
    NULL
  })
}
