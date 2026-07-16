# ==============================================================================
# Linear Associations Between the Movement-Sleep Score and Plasma Proteins
# ==============================================================================

run_lm_protein <- function(protein, score_var, data) {
  
  fml <- as.formula(paste0(
    "scale(`", protein, "`) ~ ", score_var, " + ", cov_full
  ))
  
  tryCatch({
    fit <- lm(fml, data = data)
    s   <- summary(fit)
    
    coef_row <- s$coefficients[score_var, ]
    ci       <- confint(fit)[score_var, ]
    
    data.frame(
      protein  = protein,
      exposure = score_var,
      beta     = round(coef_row["Estimate"], 4),
      SE       = round(coef_row["Std. Error"], 4),
      CI_l     = round(ci[1], 4),
      CI_u     = round(ci[2], 4),
      P        = coef_row["Pr(>|t|)"],
      R2       = s$r.squared,
      stringsAsFactors = FALSE
    )
  }, error = function(e) NULL)
}
