#!/usr/bin/env Rscript
# Forest plots of the study ATE estimates produced by paper_ctn/analyse_ctn.R.
#
# Every results csv under paper_ctn/results (including experiments/) gets a
# pdf with the same name next to it: one panel per analysis, one row per
# study, one point with its 95% interval per estimator.
#
# Run from the repository root:
#   Rscript paper_ctn/plot_results_forest.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
})

results_dir <- "paper_ctn/results"
plot_limit <- 10 # fits with |estimate| >= plot_limit are left off the plot

# Display order of the labels written by analyse_ctn.R.
study_levels <- c("CTN 67", "CTN 51")
method_levels <- c(
    "Surrogate with pooling (one-step)",
    "Surrogate with pooling (regression adjustment)",
    "Surrogate without pooling (one-step)",
    "Surrogate without pooling (regression adjustment)",
    "No surrogates (one-step)",
    "No surrogates (regression adjustment)"
)
analysis_levels <- c(
    "GLM + delta method",
    "GLM (no delta method)",
    "GLM + Bayesian bootstrap",
    "Ranger"
)
required_columns <- c(
    "problem",
    "outcome",
    "surrogates",
    "estimate",
    "ci_low",
    "ci_high",
    "study_label",
    "method_label",
    "analysis_label"
)

if (!dir.exists(results_dir)) {
    stop("Cannot find ", results_dir, ". Run from the surrogatesR repository root.")
}

forest_plot <- function(results) {
    ggplot(results, aes(x = estimate, y = study_label, shape = method_label)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        geom_point(position = position_dodge(width = 0.5), size = 2) +
        geom_errorbar(
            aes(xmin = ci_low, xmax = ci_high),
            position = position_dodge(width = 0.5),
            width = 0.25,
            linewidth = 0.5,
            orientation = "y",
            na.rm = TRUE
        ) +
        facet_wrap(~analysis_label, ncol = 2) +
        labs(
            x = "Estimated study ATE (95% CI)",
            y = "Study",
            shape = "Estimator",
            title = sprintf("%s: %s", results$problem[1], results$outcome[1]),
            subtitle = sprintf(
                "Surrogates: %s",
                gsub(",", ", ", results$surrogates[1])
            )
        ) +
        scale_shape(guide = guide_legend(reverse = TRUE)) +
        theme_bw() +
        theme(
            panel.grid.major.y = element_blank(),
            legend.position = "bottom"
        ) +
        guides(shape = guide_legend(ncol = 2))
}

csv_paths <- list.files(
    results_dir,
    pattern = "\\.csv$",
    recursive = TRUE,
    full.names = TRUE
)

for (csv_path in csv_paths) {
    results <- read.csv(csv_path)
    if (!all(required_columns %in% names(results))) {
        next # not an analyse_ctn.R results table
    }
    if (anyDuplicated(results[c("study_label", "method_label", "analysis_label")])) {
        next # several runs combined in one table (e.g. experiments all_results.csv)
    }
    n_analyses <- length(unique(results$analysis_label))

    results_plot <- results |>
        filter(is.finite(estimate), abs(estimate) < plot_limit) |>
        mutate(
            study_label = factor(study_label, levels = study_levels),
            method_label = factor(method_label, levels = method_levels),
            analysis_label = factor(analysis_label, levels = analysis_levels)
        )
    dropped <- nrow(results) - nrow(results_plot)
    if (dropped > 0) {
        cat(sprintf(
            "%s: omitting %d fit(s) with missing or |estimate| >= %g.\n",
            basename(csv_path),
            dropped,
            plot_limit
        ))
    }
    if (nrow(results_plot) == 0) {
        next
    }

    plot_path <- sub("\\.csv$", ".pdf", csv_path)
    ggsave(
        plot_path,
        forest_plot(results_plot),
        width = 12,
        height = 4 + 2.5 * ceiling(n_analyses / 2),
        dpi = 300
    )
    cat("Saved", plot_path, "\n")
}
