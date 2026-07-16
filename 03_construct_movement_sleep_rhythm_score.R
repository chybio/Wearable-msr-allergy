# ==============================================================================
# Construction of the Movement-Sleep Rhythm Score
# ==============================================================================

data <- data %>%
  mutate(
    ## 1. PA-Amplitude joint score
    PA_Amplitude_score = case_when(
      str_detect(joint_PA_pattern_Amplitude, "^Inactive_Low$") ~ 0,
      
      str_detect(joint_PA_pattern_Amplitude, "^Inactive_(Intermediate|High)$") ~ 1,
      str_detect(joint_PA_pattern_Amplitude, "^(Weekend Warrior|Regular)_Low$") ~ 1,
      
      str_detect(joint_PA_pattern_Amplitude, "^(Weekend Warrior|Regular)_(Intermediate|High)$") ~ 2,
      
      TRUE ~ NA_real_
    ),
    
    ## 2. PA-Acrpphase joint score
    PA_Acrophase_score = case_when(
      str_detect(joint_PA_pattern_Acrophase, "^Inactive_Delayed$") ~ 0,
      
      str_detect(joint_PA_pattern_Acrophase, "^Inactive_(Intermediate|Advanced)$") ~ 1,
      str_detect(joint_PA_pattern_Acrophase, "^(Weekend Warrior|Regular)_Delayed$") ~ 1,
      
      str_detect(joint_PA_pattern_Acrophase, "^(Weekend Warrior|Regular)_(Intermediate|Advanced)$") ~ 2,
      
      TRUE ~ NA_real_
    ),
    ## 3. Sleep score
    Sleep_score = case_when(
      sleep_group %in% c( "Short(<6h)") ~ 0,
      sleep_group %in% c("Normal(6-8h)", "Long(>8h)") ~ 1,
      TRUE ~ NA_real_
    ),
    
    ## 4. total PA
    TotalPA_score = case_when(
      TotalPA_group %in% c( "Low") ~ 0,
      TotalPA_group %in% c("High") ~ 1,
      TRUE ~ NA_real_
    ),

        ## 4. General interaction-informed Health score
    MSR_score = PA_Amplitude_score + PA_Acrophase_score + Sleep_score+TotalPA_score
  )

data$MSR_score_group <- dplyr::case_when(
  data$MSR_score %in% 0:1 ~ "Unfavourable",
  data$MSR_score %in% 2:5 ~ "Intermediate",
  data$MSR_score %in% 6 ~ "Favourable",
  TRUE ~ NA_character_
)
