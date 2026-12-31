library(dplyr)

dat <- readRDS('data/ukb_post_qc.rds')
dir.create('results', recursive = TRUE, showWarnings = FALSE)

for (pair in list(c('MVPA_min_week', 'MVPA_group'),
                  c('LPA_min_week', 'LPA_group'),
                  c('Total_PA', 'TotalPA_group'))) {
  x <- dat[[pair[1]]]
  dat[[pair[2]]] <- factor(ifelse(x >= median(x, na.rm = TRUE), 'High', 'Low'),
                           levels = c('High', 'Low'))
}

# PA pattern
dat$PA_pattern <- factor(ifelse(dat$MVPA_week < 150, 'Inactive',
                          ifelse(dat$top2_prop >= 0.5,
                                 'Weekend Warrior', 'Regular')),
                         levels = c('Inactive', 'Regular', 'Weekend Warrior'))

h <- dat$sleep_h_day
dat$sleep_group <- factor(ifelse(h < 6, 'Short(<6h)',
                           ifelse(h <= 8, 'Normal(6-8h)', 'Long(>8h)')),
                          levels = c('Short(<6h)', 'Normal(6-8h)', 'Long(>8h)'))

# Asthma PRS groups
prs_cut <- quantile(dat$PRS_asthma, c(1/3, 2/3), na.rm = TRUE)
dat$PRS_group <- factor(ifelse(is.na(dat$PRS_asthma), NA,
                        ifelse(dat$PRS_asthma <= prs_cut[1], 'Low',
                               ifelse(dat$PRS_asthma <= prs_cut[2],
                                      'Intermediate', 'High'))),
                        levels = c('Low', 'Intermediate', 'High'))

# Inflammatory indices
platelet <- dat$PLT
lymphocyte <- dat$Lymph
monocyte <- dat$Mono
neutrophil <- dat$Neutro
dat$SII_log <- log(ifelse(lymphocyte > 0,
                          platelet * neutrophil / lymphocyte, NA_real_))
dat$SIRI_log <- log(ifelse(lymphocyte > 0,
                           neutrophil * monocyte / lymphocyte, NA_real_))
dat$NLR_log <- log(ifelse(lymphocyte > 0,
                          neutrophil / lymphocyte, NA_real_))
dat$LMR_log <- log(ifelse(monocyte > 0,
                          lymphocyte / monocyte, NA_real_))
dat$PLR_log <- log(ifelse(lymphocyte > 0,
                          platelet / lymphocyte, NA_real_))
dat$CRP_log <- log(dat$CRP + 0.0001)
for (name in c('SII_log', 'SIRI_log', 'NLR_log', 'LMR_log',
               'PLR_log', 'CRP_log')) {
  dat[[name]][is.infinite(dat[[name]]) | is.nan(dat[[name]])] <- NA_real_
}

# CRAR group
for (pair in list(c('CRAR_amp', 'CRAR_amp_cat'),
                  c('CRAR_mes', 'CRAR_mes_cat'))) {
  dat[[pair[2]]] <- factor(ntile(dat[[pair[1]]], 3), levels = 1:3,
                           labels = c('Low', 'Intermediate', 'High'))
}
dat$CRAR_acr_cat <- factor(ntile(dat$CRAR_acr, 3), levels = 1:3,
                           labels = c('Advanced', 'Intermediate', 'Delayed'))

# Five-disease composite
codes <- c('J30', 'J45', 'L50', 'H10', 'K52')
dat$prevalent_composite_5disease <- as.integer(
  rowSums(dat[paste0('prevalent_', codes)] == 1, na.rm = TRUE) > 0)
dat$status_composite_5disease <- as.integer(
  rowSums(dat[paste0('status_', codes)] == 1, na.rm = TRUE) > 0)
dat$time_composite_5disease <- do.call(
  pmin, c(dat[paste0('time_', codes)], na.rm = TRUE))

saveRDS(dat, 'results/ukb_analysis.rds', compress = 'xz')

cutpoints <- data.frame(
  metric = c('MVPA_min_week', 'LPA_min_week', 'Total_PA',
             'CRAR_amp', 'CRAR_acr', 'CRAR_mes'),
  first_boundary = c(
    median(dat$MVPA_min_week), median(dat$LPA_min_week),
    median(dat$Total_PA),
    max(dat$CRAR_amp[dat$CRAR_amp_cat == 'Low']),
    max(dat$CRAR_acr[dat$CRAR_acr_cat == 'Advanced']),
    max(dat$CRAR_mes[dat$CRAR_mes_cat == 'Low'])
  ),
  second_boundary = c(
    rep(NA_real_, 3),
    max(dat$CRAR_amp[dat$CRAR_amp_cat == 'Intermediate']),
    max(dat$CRAR_acr[dat$CRAR_acr_cat == 'Intermediate']),
    max(dat$CRAR_mes[dat$CRAR_mes_cat == 'Intermediate'])
  )
)
write.csv(cutpoints, 'results/ukb_cutpoints.csv', row.names = FALSE)
