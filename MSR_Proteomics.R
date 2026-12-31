library(data.table)
library(dplyr)
library(survival)

# 1. Data preparation
olink <- fread("data/onlink_0_all.csv")
olink <- as.data.frame(olink)

heal <- read.csv("data/score.csv")

colnames(olink) <- toupper(colnames(olink))

olink <- olink[
  olink$OLINK_INSTANCE_0.EID %in% heal$participant.eid,
  , drop = FALSE
]

heal <- heal[
  match(olink$OLINK_INSTANCE_0.EID, heal$participant.eid),
  , drop = FALSE
]

stopifnot(
  !anyDuplicated(olink$OLINK_INSTANCE_0.EID),
  !anyDuplicated(heal$participant.eid),
  all(olink$OLINK_INSTANCE_0.EID == heal$participant.eid)
)

olink$OLINK_INSTANCE_0.EID <- NULL

# 2. Protein quality control
na_prop <- colMeans(is.na(olink))

olink_filtered <- olink[, na_prop <= 0.20, drop = FALSE]

proteins <- colnames(olink_filtered)

dat_merged <- cbind(olink_filtered, heal)

# 3. Outcomes, exposure and covariates
outcomes <- c(
  "J30", "J45", "L50", "H10", "K52",
  "composite_5disease"
)

score_var <- "MSR_score"

covars <- c(
  "age", "sex", "ethnicity", "TDI", "education_cat", "BMI",
  "smoking", "alcohol_cat", "wear_season", "assessment_center",
  "diet_quality", "NO2"
)

# 4. Protein-disease Cox regression
run_cox_protein <- function(protein, outcome, data) {
  
  time_var <- paste0("time_", outcome)
  status_var <- paste0("status_", outcome)
  
  fml <- as.formula(paste0(
    "Surv(", time_var, ", ", status_var, " == 1) ~ ",
    "scale(`", protein, "`) + ",
    paste(covars, collapse = " + ")
  ))
  
  tryCatch({
    
    fit <- coxph(fml, data = data)
    
    s <- summary(fit)
    coefs <- s$coefficients[1, ]
    ci <- s$conf.int[1, ]
    
    data.frame(
      outcome = outcome,
      protein = protein,
      n_total = s$n,
      n_event = s$nevent,
      HR = round(ci["exp(coef)"], 4),
      CI_l = round(ci["lower .95"], 4),
      CI_u = round(ci["upper .95"], 4),
      beta = round(coefs["coef"], 4),
      SE = round(coefs["se(coef)"], 4),
      Z = round(coefs["z"], 4),
      P = coefs["Pr(>|z|)"],
      row.names = NULL
    )
    
  }, error = function(e) {
    
    warning(outcome, " - ", protein, ": ", conditionMessage(e))
    NULL
    
  })
}

# 5. Cox regression and multiple testing correction
results_cox <- bind_rows(
  lapply(outcomes, function(outcome) {
    
    incident_data <- dat_merged %>%
      filter(.data[[paste0("prevalent_", outcome)]] == 0)
    
    bind_rows(
      lapply(
        proteins,
        run_cox_protein,
        outcome = outcome,
        data = incident_data
      )
    )
  })
) %>%
  filter(!is.na(P)) %>%
  group_by(outcome) %>%
  mutate(
    FDR_BH = p.adjust(P, method = "BH"),
    P_bonf = p.adjust(P, method = "bonferroni")
  ) %>%
  ungroup() %>%
  arrange(outcome, P)

sig_fdr <- results_cox %>%
  filter(FDR_BH < 0.05)

sig_nominal <- results_cox %>%
  filter(P < 0.05)

# 6. Health score-protein linear regression
run_lm_protein <- function(protein, data) {
  
  fml <- as.formula(paste0(
    "scale(`", protein, "`) ~ ",
    score_var, " + ",
    paste(covars, collapse = " + ")
  ))
  
  tryCatch({
    
    fit <- lm(fml, data = data)
    
    s <- summary(fit)
    coefs <- s$coefficients[score_var, ]
    ci <- confint(fit, parm = score_var)
    
    data.frame(
      protein = protein,
      exposure = score_var,
      beta = round(coefs["Estimate"], 4),
      SE = round(coefs["Std. Error"], 4),
      CI_l = round(ci[1, 1], 4),
      CI_u = round(ci[1, 2], 4),
      P = coefs["Pr(>|t|)"],
      R2 = s$r.squared,
      n = nobs(fit),
      row.names = NULL
    )
    
  }, error = function(e) {
    
    warning(protein, ": ", conditionMessage(e))
    NULL
    
  })
}

# 7. Linear regression and BH correction
results_score <- bind_rows(
  lapply(
    proteins,
    run_lm_protein,
    data = dat_merged
  )
) %>%
  filter(!is.na(P)) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  arrange(P)

proteins_score <- results_score %>%
  filter(FDR < 0.05) %>%
  pull(protein) %>%
  unique()

# 8. Save results
dir.create("results", showWarnings = FALSE)

protein_list_cox <- list(
  results_all = results_cox,
  sig_fdr = sig_fdr,
  sig_nominal = sig_nominal
)

protein_list_score <- list(
  score_continuous = results_score,
  sig_proteins = proteins_score
)

saveRDS(
  protein_list_cox,
  "results/Protein_disease_cox.rds"
)

saveRDS(
  protein_list_score,
  "results/MSR_protein_lm.rds"
)

