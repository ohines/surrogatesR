library(dplyr)
library(ggplot2)

data_dir <- "target"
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
outcome_col <- "tmta_comp_raw.diff"

studies_of_interest <- c("4155", "5693", "8134", "9212")
# Question: Why only these studies?
# Here are all studies after other filters:
# 4155 5693 6632 7926 8134 9212 9479
#   35   57   11    0   18   78   65
#
# Answer: 6632, 7926, 9479 are missing all outcomes/surrogates of interest.

df <- df_joint_2091 |>
    select(-any_of(near_zero_variance_cols)) |>
    filter(
        study_condition >= 0,
        primary_dx != 5,
        other_dx1 != 14,
        study_id %in% studies_of_interest,
        # Positivity filters to match study 4155:
        interview_age >= 228 & interview_age <= 768,
        pt_edu_years >= 9 & pt_edu_years <= 17,
    ) |>
    mutate(
        # race as it appears in the data after (before) after filters:
        # Asian: (26) 11
        # Black or African American: (135) 46
        # Unknown or not reported: (10) 6
        # White: (255) 125
        # <NA>: (5) 0
        race_merged = factor(case_when(
            race == "White" ~ "White",
            race == "Unknown or not reported" ~ NA_character_,
            TRUE ~ "Non-White", # Merge 'Asian' and 'Black or African American'
        ))
    )

# Plot missing data patterns for baseline and follow-up variables
candidate_predictors <- c(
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

plt_missing <- function(cols, label) {
    # get correlations with the outcome for each predictor/surrogate column
    df |>
        select(where(~ is.numeric(.))) |>
        summarise(across(
            any_of(cols),
            ~ cor(.x, df[[outcome_col]], use = "pairwise.complete.obs")
        )) |>
        t() |>
        print()

    title <- paste0("Missing Data Patterns for ", label)
    df |>
        select(all_of(c("study_id", cols))) |>
        naniar::gg_miss_fct(study_id) +
        labs(title = title) +
        theme_minimal()
}

plt_baseline <- plt_missing(baseline_cols, "Baseline Variables")
plt_follow_up <- plt_missing(follow_up_cols, "Follow-up Variables")
plt_diff <- plt_missing(diff_cols, "Difference Variables")
plt_cov <- plt_missing(candidate_predictors, "Predictor Variables")

gridExtra::grid.arrange(plt_baseline, plt_follow_up, plt_cov, nrow = 1)

# # Get grouped mean of fas_n_responses.bsln by study_id
# tbl_fas_n <- aggregate(fas_n_responses.bsln ~ study_id, mean, data = df)
# df <- df |>
#     left_join(tbl_fas_n, by = "study_id", suffix = c("", ".study_mean")) |>
#     mutate(
#         fas_n_responses.bsln.imputed = coalesce(
#             fas_n_responses.bsln,
#             fas_n_responses.bsln.study_mean
#         )
#     )
surrogate_cols <- c(
    # "wcst_persev_errors.fllwp",
    # "wcst_percent_conceptual.fllwp",
    # "wcst_percent_concep_scaled.fllwp",
    "wcst_nonpersev_errors.diff",
    "sbs_total.diff",
    "bprs_unus.diff"
)
surrogate_col_indicators <- paste0(surrogate_cols, ".observed")
# create missing indicators and impute zeros for surrogate columns
df <- df |>
    mutate(across(
        all_of(surrogate_cols),
        ~ !is.na(.x),
        .names = "{.col}.observed"
    )) |>
    mutate(across(all_of(surrogate_cols), ~ coalesce(.x, 0))) |>
    rowwise() |>
    mutate(
        any_surrogate_observed = any(c_across(all_of(surrogate_col_indicators)))
    ) |>
    ungroup()

arrow::write_parquet(df, file.path(data_dir, "analysis_2091.parquet"))

# Estimate treatment effect using surrogatesR package

exposure.formula <- as.formula("study_condition ~ 1")

x_cols <- c("interview_age", "pt_edu_years", "sex")

is.not.na <- function(x) !is.na(x)

estimate <- function(study_id, method) {
    sample.indicator <- df$study_id == study_id

    # surrogatesR::
    teffects(
        exposure.formula = exposure.formula,
        outcome.formula = as.formula(paste(
            outcome_col,
            "~",
            paste(x_cols, collapse = "+")
        )),
        surrogate.formula = as.formula(paste(
            outcome_col,
            "~",
            paste(
                c(x_cols, surrogate_cols, surrogate_col_indicators),
                collapse = "+"
            )
        )),
        outcome.family = "gaussian",
        outcome.indicator = is.not.na(df[[outcome_col]]),
        sample.indicator = sample.indicator,
        surrogate.indicator = df$any_surrogate_observed,
        data = df,
        method = method
    )
}

# Run analysis and save plots

method_labels <- c(
    "RA-surrogate-pooled" = "Surrogate with pooling",
    "RA-surrogate-unpooled" = "Surrogates without pooling",
    "RA-outcome" = "No surrogates"
)
inputs <- expand.grid(study = studies_of_interest, method = names(method_labels))

results <- apply(inputs, 1, function(row) {
    study_id <- row[[1]]
    method <- row[[2]]
    cat("Estimating for study", study_id, "using method", method, "\n")
    estimate(study_id, method)
})

inputs["estimate"] <- sapply(results, function(res) res$coefs[1])
inputs["std.error"] <- sapply(results, function(res) res$std.err[1])
study_names <- c(
    "5693" = "Bell et al. (2008)",
    "8134" = "Wykes et al. (2007b)",
    "9212" = "Wykes et al. (2007a)",
    "4155" = "Wykes et al. (1999)"
)
inputs["study"] <- study_names[as.character(inputs$study)]
inputs["study"] <- factor(inputs$study, levels = study_names)
inputs["method"] <- method_labels[as.character(inputs$method)]
inputs["method"] <- factor(inputs$method, levels = method_labels)
inputs <- inputs |>
    mutate(
        ci_low = estimate - 1.96 * std.error,
        ci_high = estimate + 1.96 * std.error,
    )
print(inputs)

# forest plot
plt <- ggplot(inputs, aes(x = estimate, y = study, shape = method)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(position = position_dodge(width = 0.4), size = 2) +
    geom_errorbarh(
        aes(xmin = ci_low, xmax = ci_high),
        position = position_dodge(width = 0.4),
        height = 0.25,
        size = 0.5
    ) +
    labs(
        x = "Estimated Study ATE (95% CI)",
        y = "Study",
        shape = "Estimator"
    ) +
    scale_shape(guide = guide_legend(reverse = TRUE)) +
    theme_minimal() +
    theme(panel.grid.major.y = element_blank())

ggsave(
    filename = file.path(data_dir, "doctrs_tmta_without_exclusions.pdf"),
    plot = plt,
    width = 8,
    height = 4,
    units = "in",
    dpi = 300
)
