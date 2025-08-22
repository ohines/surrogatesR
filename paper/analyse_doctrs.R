library(dplyr)

data_dir <- "Data"
df_joint_2091 <- arrow::read_parquet(file.path(data_dir, "joint_2091.parquet"))

# Prepare data for analysis
near_zero_variance_cols <- colnames(df_joint_2091)[caret::nearZeroVar(
    df_joint_2091
)]
# Zero variance columns:
# dsm_icd_code
# other_dx2
# instrumental_role
# sbs_inapp_sexual
# sbs_suicidal
# sbs_violent
# norms_mccb
# saps_pftd8

follow_up_cols <- grep(follow_up_suffix, names(df_joint_2091), value = TRUE)
baseline_cols <- grep(baseline_suffix, names(df_joint_2091), value = TRUE)
diff_cols <- grep(difference_suffix, names(df_joint_2091), value = TRUE)

df_analysis_2091 <- df_joint_2091 |>
    select(-any_of(near_zero_variance_cols)) |>
    mutate(
        race = factor(case_when(
            race == "White" ~ "White",
            race == "Unknown or not reported" ~ NA_character_,
            TRUE ~ "Non-White", # Merge 'Asian' and 'Black or African American'
        ))
    ) |>
    filter(
        study_condition >= 0,
        primary_dx != 5,
        other_dx1 != 14,
        # Positivity filters to match study 4155:
        interview_age >= 228 & interview_age <= 768,
        pt_edu_years >= 9 & pt_edu_years <= 17,
    )

arrow::write_parquet(
    df_analysis_2091,
    file.path(out_dir, "analysis_2091.parquet")
)
