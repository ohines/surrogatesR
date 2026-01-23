library(dplyr)
library(ggplot2)
library(surrogatesR)


data_dir <- "target"

x_cols <- c("interview_age", "pt_edu_years", "sex")
surrogate_cols <- c(
    "wcst_nonpersev_errors.diff",
    "bprs_unus.diff",
    "sbs_total.diff"
)
outcome_col <- "tmta_comp_raw.diff"
exposure_col <- "study_condition"
surrogate_col_indicators <- paste0(surrogate_cols, ".observed")
outcome_col_indicator <- paste0(outcome_col, ".observed")

load_data <- function() {
    arrow::read_parquet(file.path(data_dir, "analysis_2091.parquet")) |>
        select(all_of(c(
            x_cols,
            surrogate_cols,
            outcome_col,
            exposure_col,
            surrogate_col_indicators,
            outcome_col_indicator,
            "study_id",
            "any_surrogate_observed"
        )))
}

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
inputs <- expand.grid(study = names(study_names), method = names(method_labels))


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


get_synthetic_data <- function(data) {
    # Linter cannot parse column names in mutate so turn off here.
    # nolint start object_name_linter
    df <- data |>
        mutate(
            # Surrogates and outcome will be noisy measurements of latent improvement
            latent_cognitive_improvement_untreated = 0.1 *
                pt_edu_years -
                0.01 * interview_age,
            latent_cognitive_improvement_treated = 1 +
                latent_cognitive_improvement_untreated,
            latent_cognitive_improvement = rnorm(
                n(),
                mean = ifelse(
                    study_condition == 1,
                    latent_cognitive_improvement_treated,
                    latent_cognitive_improvement_untreated
                )
            ),
            # Add a correlation structure between the errors
            noise1 = rnorm(n()),
            noise2 = rnorm(n()),
            noise3 = rnorm(n()),
            noise4 = rnorm(n()),
            wcst_nonpersev_errors.diff = latent_cognitive_improvement + noise1,
            bprs_unus.diff = latent_cognitive_improvement + noise2,
            sbs_total.diff = latent_cognitive_improvement + noise3,
            tmta_comp_raw.diff = latent_cognitive_improvement +
                sqrt(2) * (noise1 + noise4),
        ) |>
        # Apply masking as in the real data
        mutate(
            tmta_comp_raw.diff = if_else(
                tmta_comp_raw.diff.observed,
                tmta_comp_raw.diff,
                0
            ),
            wcst_nonpersev_errors.diff = if_else(
                wcst_nonpersev_errors.diff.observed,
                wcst_nonpersev_errors.diff,
                0
            ),
            bprs_unus.diff = if_else(
                bprs_unus.diff.observed,
                bprs_unus.diff,
                0
            ),
            sbs_total.diff = if_else(
                sbs_total.diff.observed,
                sbs_total.diff,
                0
            ),
        )
    # nolint end
    df
}

run_simulations <- function(data, n_simulations, inputs) {
    do_run <- function(run_number) {
        get_synthetic_data(data) |>
            get_results(inputs) |>
            mutate(run_number = run_number)
    }

    1:n_simulations |> lapply(do_run) |> bind_rows()
}


set.seed(123)
n_simulations <- 1000
df <- load_data()
results <- run_simulations(df, n_simulations, inputs)
save_path <- file.path(data_dir, "semisynthetic_results.parquet")
arrow::write_parquet(results, save_path)
print(sprintf("Saved results to %s", save_path))

results_summary <- results |>
    group_by(study, method) |>
    summarize(
        mean_estimate = mean(estimate),
        sd_estimate = sd(estimate),
        mean_std_error = mean(std.error),
        coverage = mean((ci_low <= 1) & (ci_high >= 1)),
        n = n(),
        quantile_ci_low = quantile(estimate, 0.025),
        quantile_ci_high = quantile(estimate, 0.975),
        .groups = "drop"
    )

# Results Summary:
#  1 Bell et al. (2008)   Surrogate with pool…         0.993       0.432          0.332    0.857  1000
#  2 Bell et al. (2008)   Surrogates without …         0.997       0.551          0.443    0.886  1000
#  3 Bell et al. (2008)   No surrogates                0.994       0.725          0.506    0.796  1000
#  4 Wykes et al. (2007b) Surrogate with pool…         1.02        0.733          0.560    0.858  1000
#  5 Wykes et al. (2007b) Surrogates without …         1.01        1.04           0.781    0.859  1000
#  6 Wykes et al. (2007b) No surrogates                1.04        1.26           0.958    0.844  1000
#  7 Wykes et al. (2007a) Surrogate with pool…         0.995       0.339          0.278    0.895  1000
#  8 Wykes et al. (2007a) Surrogates without …         0.992       0.405          0.344    0.902  1000
#  9 Wykes et al. (2007a) No surrogates                1.01        0.551          0.433    0.861  1000
# 10 Wykes et al. (1999)  Surrogate with pool…         0.995       0.333          0.290    0.909  1000
# 11 Wykes et al. (1999)  Surrogates without …         1.00        0.479          0.420    0.907  1000
# 12 Wykes et al. (1999)  No surrogates                1.00        0.507          0.422    0.876  1000

plt <- results_summary |>
    mutate(
        bias = mean_estimate - 1,
        ci_low = bias - 1.959964 * sd_estimate / sqrt(n), # nolint: object_usage_linter
        ci_high = bias + 1.959964 * sd_estimate / sqrt(n),
    ) |>
    ggplot(aes(x = bias, y = study, shape = method)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(position = position_dodge(width = 0.4), size = 2) +
    geom_errorbarh(
        aes(xmin = ci_low, xmax = ci_high),
        position = position_dodge(width = 0.4),
        width = 0.25,
        size = 0.5
    ) +
    labs(
        x = "Simulated Bias in Study ATE (95% CI over 1000 runs)",
        y = "Study",
        shape = "Estimator"
    ) +
    scale_shape(guide = guide_legend(reverse = TRUE)) +
    theme_minimal() +
    theme(panel.grid.major.y = element_blank())

save_path <- file.path(data_dir, "semi_synthetic_bias_ci.pdf")
ggsave(
    filename = save_path,
    plot = plt,
    width = 8,
    height = 4,
    units = "in",
    dpi = 300
)
