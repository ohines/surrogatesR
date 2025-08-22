library(dplyr)
library(ggplot2)

data_dir <- "Data"
df_joint_2091 <- arrow::read_parquet(file.path(data_dir, "joint_2091.parquet"))

follow_up_suffix <- ".fllwp"
baseline_suffix <- ".bsln"
difference_suffix <- ".diff"

near_zero_variance_cols <- colnames(df_joint_2091)[caret::nearZeroVar(
    df_joint_2091
)]
cat(
    "Near zero variance cols will be removed:\n\t",
    paste(near_zero_variance_cols, "\n\t"),
    "\n",
    sep = ""
)
# Near zero variance cols will be removed:
#         dsm_icd_code
#         other_dx2
#         instrumental_role
#         sbs_inapp_sexual
#         sbs_suicidal
#         sbs_violent
#         norms_mccb
#         rses_total
#         saps_pftd8

follow_up_cols <- grep(follow_up_suffix, names(df_joint_2091), value = TRUE)
baseline_cols <- grep(baseline_suffix, names(df_joint_2091), value = TRUE)
diff_cols <- grep(difference_suffix, names(df_joint_2091), value = TRUE)

studies_of_interest <- c("4155", "5693", "8134", "9212")
# Question: Why only these studies?
# Here are all studies after other filters:
# 4155 5693 6632 7926 8134 9212 9479
#   35   57   11    0   18   78   65
#
# Answer: 6632, 7926, 9479 are missing all outcomes/surrogates of interest.

df <- df_joint_2091 |>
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
        study_id %in% studies_of_interest,
        # Positivity filters to match study 4155:
        interview_age >= 228 & interview_age <= 768,
        pt_edu_years >= 9 & pt_edu_years <= 17,
    )

arrow::write_parquet(df, file.path(data_dir, "analysis_2091.parquet"))

# specify outcome of interest, treatment and study indicator
y <- "tmta_comp_raw.diff"
a <- "study_condition"
s <- "study_id"
# demographic specify covariates
x_cols <- c(
    "interview_age",
    "pt_edu_years",
    "pt_marital_orig",
    "race",
    "sex",
    "pt_edu_cat",
    "mother_edu_cat",
    "father_edu_cat",
    "age_1st_hosp",
    "age_1st_sx"
)


# Plot missing data patterns for baseline and follow-up variables
plt_missing <- function(cols, label) {
    title <- paste0("Missing Data Patterns for ", label)
    df |>
        select(all_of(c("study_id", cols))) |>
        naniar::gg_miss_fct(study_id) +
        labs(title = title) +
        theme_minimal()
}
plt_baseline <- plt_missing(baseline_cols, "Baseline Variables")
plt_follow_up <- plt_missing(follow_up_cols, "Follow-up Variables")
plt_demog <- plt_missing(x_cols, "Demographic Variables")

gridExtra::grid.arrange(plt_baseline, plt_follow_up, plt_demog, nrow = 1)
