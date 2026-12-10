#!/usr/bin/env Rscript
# Histograms of the observed ASI family/social composite score at baseline
# (week 0) and at week 24, from the harmonized CTN 51 / CTN 67 data.
#
# Only CTN 51 has the score at either time point, so the plots show CTN 51; the
# counts for every study are printed. Two figures are written to paper_ctn/results:
#   composite_score_histograms.pdf/.png          by time point and treatment arm
#   composite_score_histograms_pooled.pdf/.png   by time point, arms pooled
#
# Run from the repository root:
#   Rscript paper_ctn/plot_composite_distribution.R

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})

data_path <- "paper_ctn/data/harmonized_51_67_01312025_factored.rds"
out_dir <- "paper_ctn/results"
binwidth <- 0.05

if (!file.exists(data_path)) {
    stop(
        "Cannot find ",
        data_path,
        ". Run from the surrogatesR repository root."
    )
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df <- readRDS(data_path) |>
    as_tibble() |>
    mutate(
        study = paste("CTN", project),
        arm = recode(
            as.character(medicine_assigned),
            bup = "BUP-NX",
            nal = "XR-NTX",
            tau = "TAU"
        ),
        arm = factor(arm, levels = c("BUP-NX", "XR-NTX", "TAU"))
    )

long <- df |>
    select(
        study,
        arm,
        `Baseline (week 0)` = composite_score_wk00,
        `Week 24` = composite_score
    ) |>
    pivot_longer(
        c(`Baseline (week 0)`, `Week 24`),
        names_to = "timepoint",
        values_to = "score"
    ) |>
    mutate(
        timepoint = factor(
            timepoint,
            levels = c("Baseline (week 0)", "Week 24")
        )
    )

availability <- long |>
    group_by(study, arm, timepoint) |>
    summarise(n = n(), observed = sum(!is.na(score)), .groups = "drop")
cat("Observed composite scores by study, arm and time point:\n")
print(as.data.frame(availability), row.names = FALSE)

obs <- long |> filter(!is.na(score))

summarise_panel <- function(d, ...) {
    d |>
        group_by(...) |>
        summarise(
            n = n(),
            share_zero = mean(score == 0),
            median = median(score),
            mean = mean(score),
            label = sprintf(
                "n = %d\n%.0f%% at zero\nmedian %.2f",
                n,
                100 * share_zero,
                median
            ),
            .groups = "drop"
        )
}

fill_colour <- "#4C78A8"
base_theme <- theme_minimal(base_size = 11) +
    theme(
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey88"),
        strip.text = element_text(face = "bold"),
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.title.position = "plot",
        plot.caption = element_text(colour = "grey40", hjust = 0),
        panel.spacing.x = unit(1.5, "lines")
    )

make_plot <- function(d, panel_summary, facets, title) {
    ggplot(d, aes(x = score)) +
        geom_histogram(
            binwidth = binwidth,
            boundary = 0,
            closed = "left",
            fill = fill_colour,
            colour = "white",
            linewidth = 0.3
        ) +
        geom_text(
            data = panel_summary,
            aes(x = Inf, y = Inf, label = label),
            hjust = 1.05,
            vjust = 1.2,
            size = 3,
            colour = "grey25",
            lineheight = 0.95,
            inherit.aes = FALSE
        ) +
        facets +
        scale_x_continuous(
            breaks = seq(0, 1, 0.25),
            expand = expansion(mult = c(0, 0.04))
        ) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
        coord_cartesian(xlim = c(-binwidth / 2, 1)) +
        labs(title = title, x = "Composite score", y = "Participants") +
        base_theme
}

panel_arm <- summarise_panel(obs, timepoint, arm)
p_arm <- make_plot(
    obs,
    panel_arm,
    facet_grid(timepoint ~ arm),
    "Composite score distributions by time point and treatment arm"
)
panel_pooled <- summarise_panel(obs, timepoint)
p_pooled <- make_plot(
    obs,
    panel_pooled,
    facet_wrap(~timepoint, ncol = 2),
    "Composite score distributions by time point, arms pooled"
)

for (item in list(
    list(p_arm, "composite_score_histograms", 8, 5.2),
    list(p_pooled, "composite_score_histograms_pooled", 8, 3.6)
)) {
    for (ext in c("pdf", "png")) {
        path <- file.path(out_dir, paste0(item[[2]], ".", ext))
        ggsave(
            path,
            item[[1]],
            width = item[[3]],
            height = item[[4]],
            dpi = 300,
            bg = "white"
        )
        cat("Saved", path, "\n")
    }
}

summary_path <- file.path(out_dir, "composite_score_distribution_summary.csv")
write.csv(
    bind_rows(
        panel_arm |> mutate(arm = as.character(arm)),
        panel_pooled |> mutate(arm = "pooled")
    ) |>
        select(-label),
    summary_path,
    row.names = FALSE
)
cat("Saved", summary_path, "\n")
