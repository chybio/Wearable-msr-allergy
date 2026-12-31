library(dplyr)

heal <- read.csv("data/score.csv")

# 1. Data preparation
BA_infla <- c(
  "SII_log", "SIRI_log", "NLR_log", "LMR_log",
  "PLR_log", "CRP_log", "kdm_res", "phenoage_res"
)

health_levels <- c("Favourable", "Intermediate", "Unfavourable")

heal <- heal %>%
  filter(if_all(all_of(BA_infla), ~ !is.na(.x))) %>%
  mutate(
    MSR_group = factor(
      MSR_group,
      levels = health_levels
    )
  )

# 2. Covariates
covars <- c(
  "age", "sex", "ethnicity", "TDI", "education_cat", "BMI",
  "smoking", "alcohol_cat", "wear_season", "assessment_center",
  "diet_quality", "NO2"
)

# 3. Multivariable linear regression
run_lm_inflammation <- function(marker, data) {
  
  fml <- reformulate(
    termlabels = c("MSR_group", covars),
    response = marker
  )
  
  fit <- lm(fml, data = data)
  
  coefs <- summary(fit)$coefficients
  ci <- confint(fit)
  
  terms_x <- paste0("MSR_group", health_levels[-1])
  
  data.frame(
    marker = marker,
    model = "group",
    term = health_levels[-1],
    beta = round(coefs[terms_x, "Estimate"], 4),
    SE = round(coefs[terms_x, "Std. Error"], 4),
    CI_l = round(ci[terms_x, 1], 4),
    CI_u = round(ci[terms_x, 2], 4),
    P = coefs[terms_x, "Pr(>|t|)"],
    n = nobs(fit),
    row.names = NULL
  )
}

# 4. BH correction
results_inflammation <- bind_rows(
  lapply(BA_infla, run_lm_inflammation, data = heal)
) %>%
  group_by(marker) %>%
  mutate(FDR = p.adjust(P, method = "BH")) %>%
  ungroup() %>%
  mutate(outcome = "MSR_group") %>%
  arrange(marker, P)

# 5. Save results
dir.create("results", showWarnings = FALSE)

write.csv(
  results_inflammation,
  "results/MSR_biomarker_regression.csv",
  row.names = FALSE
)
