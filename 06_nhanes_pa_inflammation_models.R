# ==============================================================================
# Associations Between Physical Activity and Inflammatory Biomarkers in NHANES
# ==============================================================================

pa_binary_inflammation <- list()

for (cfg in pa_group_cfg) {
  for (inf in inflammation_vars) {
    rhs <- paste(cfg$var, cov_full, sep = " + ")
    fml <- as.formula(paste0(inf, " ~ ", rhs))
    
    cat("\nFitting:", cfg$label, "->", inf, "\n")
    cat("Formula:", deparse(fml), "\n")
    
    fit <- lm(
      fml,
      data = dat
    )
    
    ref_row <- data.table(
      exposure = cfg$var,
      outcome = inf,
      term = paste0(cfg$var, "Low"),
      beta = 0,
      lower_95CI = 0,
      upper_95CI = 0,
      p_value = NA_real_
    )
    
    high_row <- extract_beta_lm(
      model = fit,
      term = paste0(cfg$var, "High"),
      exposure = cfg$var,
      outcome = inf
    )
    
    pa_binary_inflammation[[length(pa_binary_inflammation) + 1]] <- rbindlist(
      list(ref_row, high_row),
      fill = TRUE
    )
  }
}
