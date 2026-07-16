# ==============================================================================
# Associations of Plasma Proteins with Incident Health Outcomes
# ==============================================================================

run_cox_protein <- function(protein, outcome, data) {
  
  data <- get_incident_data(data, outcome)
  
  time_var   <- paste0("time_",   outcome)
  status_var <- paste0("status_", outcome)
  
  fml <- as.formula(paste0(
    "Surv(", time_var, ", ", status_var, ") ~ scale(`",
    protein, "`) + ", cov_full
  ))
  
  tryCatch({
    fit <- coxph(fml, data = data)
    s   <- summary(fit)
    
    coef_row <- s$coefficients[1, ]
    ci_row   <- s$conf.int[1, ]
    
    data.frame(
      outcome  = outcome,
      protein  = protein,
      n_total  = s$n,
      n_event  = s$nevent,
      HR       = round(ci_row["exp(coef)"],    4),
      CI_l     = round(ci_row["lower .95"],    4),
      CI_u     = round(ci_row["upper .95"],    4),
      beta     = round(coef_row["coef"],       4),
      SE       = round(coef_row["se(coef)"],   4),
      Z        = round(coef_row["z"],          4),
      P        = coef_row["Pr(>|z|)"],
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      outcome = outcome, protein = protein,
      n_total = NA, n_event = NA,
      HR = NA, CI_l = NA, CI_u = NA,
      beta = NA, SE = NA, Z = NA, P = NA,
      stringsAsFactors = FALSE
    )
  })
}
