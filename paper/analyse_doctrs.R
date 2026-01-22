library(dplyr)
library(ggplot2)
library(surrogatesR)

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
# Answer: 6632, 7926, 9479 are missing all outcomes/surrogates of interest.

df <- df_joint_2091 |>
    select(-any_of(near_zero_variance_cols)) |>
    filter(
        study_condition >= 0,
        primary_dx != 5,
        other_dx1 != 14,
        study_id %in% studies_of_interest,
        # Positivity exclusion filters to match study 4155:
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
        )),
    )

# Here are the study counts before and after filtering:
# 4155 5693 6632 7926 8134 9212 9479
#   35   77   53   58   40   85   83
#
# 4155 5693 6632 7926 8134 9212 9479
#   35   57    0    0   18   78    0

# raw_complete_case_diff <- mean(df$tmta_comp_raw.diff, na.rm = TRUE)
# treated_complete_case_diff <- weighted.mean(
#     df$tmta_comp_raw.diff,
#     df$study_condition,
#     na.rm = TRUE
# )
# control_complete_case_diff <- weighted.mean(
#     df$tmta_comp_raw.diff,
#     1 - df$study_condition,
#     na.rm = TRUE
# )
# raw_treatment_effect <- treated_complete_case_diff - control_complete_case_diff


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

both_non_missing <- function(col1, col2) {
    sum(!is.na(col1) & !is.na(col2))
}

plt_missing <- function(cols, label) {
    # get correlations with the outcome for each predictor/surrogate column
    x_cov <- df |>
        select(where(~ is.numeric(.))) |>
        summarise(across(
            any_of(cols),
            ~ cor(.x, df[[outcome_col]], use = "pairwise.complete.obs")
        )) |>
        t()

    x_missings <- df |>
        select(where(~ is.numeric(.))) |>
        summarise(across(
            any_of(cols),
            ~ both_non_missing(.x, df[[outcome_col]])
        )) |>
        t()

    cbind(x_cov, x_missings) |> print()

    title <- paste0("Missing Data Patterns for ", label)
    df |>
        select(all_of(c("study_id", cols))) |>
        naniar::gg_miss_fct(study_id) + # nolint: object_usage_linter
        labs(title = title) +
        theme_minimal()
}

plt_baseline <- plt_missing(baseline_cols, "Baseline Variables")
plt_follow_up <- plt_missing(follow_up_cols, "Follow-up Variables")
plt_diff <- plt_missing(diff_cols, "Difference Variables")
plt_cov <- plt_missing(candidate_predictors, "Predictor Variables")

gridExtra::grid.arrange(plt_baseline, plt_follow_up, plt_cov, nrow = 1)

x_cols <- c("interview_age", "pt_edu_years", "sex")
surrogate_cols <- c(
    # "wcst_persev_errors.fllwp",
    # "wcst_percent_conceptual.fllwp",
    # "wcst_percent_concep_scaled.fllwp",
    # "bprs_total.diff",
    "wcst_nonpersev_errors.diff",
    "bprs_unus.diff",
    "sbs_total.diff"
)
surrogate_col_indicators <- paste0(surrogate_cols, ".observed")
outcome_col_indicator <- paste0(outcome_col, ".observed")

# # create missing indicators and impute zeros for surrogate columns
df <- df |>
    mutate(across(
        all_of(c(surrogate_cols, outcome_col)),
        ~ !is.na(.x),
        .names = "{.col}.observed"
    )) |>
    mutate(across(all_of(c(surrogate_cols, outcome_col)), ~ coalesce(.x, 0))) |>
    rowwise() |>
    mutate(
        any_surrogate_observed = any(c_across(all_of(
            surrogate_col_indicators
        ))),
    ) |>
    ungroup()
df[["pattern"]] <- df[[surrogate_col_indicators[1]]] +
    2 * df[[surrogate_col_indicators[2]]] +
    4 * df[[surrogate_col_indicators[3]]]
df$pattern <- factor(
    df$pattern,
    levels = 0:7,
    labels = c("000", "100", "010", "110", "001", "101", "011", "111")
)
tab <- table(df$study_id, df$pattern)
print(tab)
# Missing surrogate patterns by study:
#        000 100 010 110 001 101 011 111
#   4155   5   0   0   0   1   0   0  29
#   5693  23  34   0   0   0   0   0   0
#   6632   0   0   0   0   0   0   0   0
#   7926   0   0   0   0   0   0   0   0
#   8134   1   0   2   0   1   2   1  11
#   9212   6   2   0   0  11  59   0   0
#   9479   0   0   0   0   0   0   0   0

arrow::write_parquet(df, file.path(data_dir, "analysis_2091.parquet"))

# Estimate treatment effect using surrogatesR package
exposure.formula <- as.formula("study_condition ~ 1")
outcome.formula <- as.formula(paste(
    outcome_col,
    "~",
    paste(x_cols, collapse = "+")
))
surrogate.formula <- as.formula(paste(
    outcome_col,
    "~",
    paste(c(x_cols, surrogate_cols), collapse = "+")
))
surrogate.indicator.cols <- list(
    column = surrogate_cols,
    indicator = surrogate_col_indicators
)


estimate <- function(study_id, method, data) {
    sample.indicator <- data$study_id == study_id
    outcome.indicator <- data[[outcome_col_indicator]]
    surrogate.indicator <- data[["any_surrogate_observed"]]

    surrogatesR::teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.family = "gaussian",
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        surrogate.indicator = surrogate.indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = data,
        method = method
    )
}


# Run analysis and save plots
study_names <- c(
    "5693" = "Bell et al. (2008)",
    "8134" = "Wykes et al. (2007b)",
    "9212" = "Wykes et al. (2007a)",
    "4155" = "Wykes et al. (1999)"
)
method_labels <- c(
    "RA-surrogate-pooled" = "Surrogate with pooling",
    "RA-surrogate-unpooled" = "Surrogates without pooling",
    "RA-outcome" = "No surrogates"
)
inputs <- expand.grid(
    study = names(study_names),
    method = names(method_labels)
)


get_results <- function(data, inputs) {
    results <- inputs |>
        apply(1, function(row) {
            estimate(study_id = row[[1]], method = row[[2]], data = data)
        })
    output <- inputs
    output["estimate"] <- results |> sapply(function(res) res$coefs[1])
    output["std.error"] <- results |> sapply(function(res) res$std.err[1])
    output["study"] <- study_names[as.character(output$study)]
    output["study"] <- factor(output$study, levels = study_names)
    output["method"] <- method_labels[as.character(output$method)]
    output["method"] <- factor(output$method, levels = method_labels)
    output <- output |>
        mutate(
            ci_low = estimate - 1.959964 * std.error, # nolint: object_usage_linter
            ci_high = estimate + 1.959964 * std.error,
        )
    output
}


results <- get_results(df, inputs)
print(results)

plt <- results |>
    ggplot(aes(x = estimate, y = study, shape = method)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(position = position_dodge(width = 0.4), size = 2) +
    geom_errorbarh(
        aes(xmin = ci_low, xmax = ci_high),
        position = position_dodge(width = 0.4),
        width = 0.25,
        size = 0.5
    ) +
    labs(x = "Estimated Study ATE (95% CI)", y = "Study", shape = "Estimator") +
    scale_shape(guide = guide_legend(reverse = TRUE)) +
    theme_minimal() +
    theme(panel.grid.major.y = element_blank())

save_path <- file.path(data_dir, "doctrs_tmta_with_exclusions.pdf")
ggsave(
    filename = save_path,
    plot = plt,
    width = 8,
    height = 4,
    units = "in",
    dpi = 300
)
print(sprintf("Saved plot to %s", save_path))
