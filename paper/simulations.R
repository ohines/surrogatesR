library(surrogatesR)

data_dir <- "target"

truth <- function(
    gamma_u = 1,
    alpha_a = 1,
    alpha_wa = 1,
    gamma_at = 1,
    beta_u = 1,
    beta_s = 1,
    beta_a = 1,
    beta_wa = 1,
    gamma_t = 1
) {
    ate_0 <- gamma_u *
        (alpha_a - alpha_wa) -
        gamma_at * (1 + beta_u) +
        (gamma_t + gamma_at) *
            (beta_a - beta_wa + beta_u * (alpha_a - alpha_wa))
    ate_1 <- 2 +
        gamma_u * (alpha_a + alpha_wa) +
        gamma_at * (1 + beta_u + beta_s) +
        (gamma_t + gamma_at) *
            (beta_a + beta_wa + beta_u * (alpha_a + alpha_wa))
    c(ate_0, ate_1)
}

dgp <- function(
    n0,
    n1,
    gamma_u = 1,
    alpha_a = 1,
    alpha_wa = 1,
    gamma_at = 1,
    beta_u = 1,
    beta_s = 1,
    beta_a = 1,
    beta_wa = 1,
    gamma_t = 1
) {
    n <- n0 + n1
    S <- c(rep(0, n0), rep(1, n1))
    W <- rnorm(n, 2 * S - 1)
    A <- rbinom(n, 1, plogis((2 * S - 1) * (1 + W)))
    U <- rnorm(n, W + alpha_a * A + alpha_wa * W * A)
    TT <- rnorm(n, (beta_s * S + W + beta_u * U) + A * (beta_a + beta_wa * W))
    TT_indicator <- rbinom(n, 1, 0.9)
    Y <- rnorm(
        n,
        (W + gamma_u * U + gamma_t * TT) + A * (1 + W + gamma_at * TT)
    )
    dplyr::tibble(S, W, A, TT, Y, TT_indicator)
}
# library(ggdag)

# dag <- dagify(
#     Y ~ W + U + A + TT,
#     TT ~ W + S + U + A,
#     U ~ W + A,
#     A ~ W + S,
#     W ~ S,
#     coords = list(
#         x = c(S = 0, W = 1, A = 2, U = 2, TT = 3, Y = 4),
#         y = c(S = 2, W = 2, A = 3, U = 1, TT = 2, Y = 2)
#     )
# )

# ggdag::ggdag(dag) +
#     ggdag::theme_dag()

all_estimators <- function(df) {
    exposure.formula <- A ~ 1
    outcome.formula <- Y ~ W
    surrogate.formula <- Y ~ W + TT
    outcome.indicator <- df$S == 0
    study0 <- df$S == 0
    study1 <- df$S == 1
    surrogate.indicator.cols <- list(
        columns = c("TT"),
        indicator = c("TT_indicator")
    )

    # Compute outcome regression estimators
    ate0_or <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = study0,
        data = df,
        method = "RA-outcome"
    )
    ate1_or <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = study1,
        data = df,
        method = "RA-outcome"
    )

    # Compute surrogate-based estimators without pooling
    ate0_surr <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = study0,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "RA-surrogate-unpooled"
    )
    ate1_surr <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = study1,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "RA-surrogate-unpooled"
    )

    # Compute surrogate-based estimators with pooling
    ate0_pool <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = study0,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "RA-surrogate-pooled"
    )
    ate1_pool <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = study1,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "RA-surrogate-pooled"
    )

    # oracle estimator as if outcomes were observed
    ate1_oracle <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        outcome.indicator = study1,
        sample.indicator = study1,
        data = df,
        method = "RA-outcome"
    )

    list(
        ate0_or,
        ate0_surr,
        ate0_pool,
        ate0_or, # outcome regression is oracle for study 0
        ate1_or,
        ate1_surr,
        ate1_pool,
        ate1_oracle
    )
}

run_simulation <- function(
    n_reps,
    setting_number,
    gamma_u = 1,
    alpha_a = 1,
    alpha_wa = 1,
    gamma_at = 1,
    beta_u = 1,
    beta_s = 1,
    beta_a = 1,
    beta_wa = 1,
    gamma_t = 1
) {
    true_values <- dplyr::tibble(
        estimand = c("ate0", "ate1"),
        true_value = truth(
            gamma_u,
            alpha_a,
            alpha_wa,
            gamma_at,
            beta_u,
            beta_s,
            beta_a,
            beta_wa,
            gamma_t
        )
    )
    results <- sapply(1:n_reps, function(i) {
        df <- dgp(
            1000,
            1000,
            gamma_u,
            alpha_a,
            alpha_wa,
            gamma_at,
            beta_u,
            beta_s,
            beta_a,
            beta_wa,
            gamma_t
        )
        ests <- all_estimators(df)
        ests_coefs <- sapply(ests, function(x) x$coefs)
        ests_std_errs <- sapply(ests, function(x) x$std.err)
        c(ests_coefs, ests_std_errs)
    }) |>
        t()

    result_names <- expand.grid(
        c("or", "surr", "pool", "oracle"),
        c("ate0", "ate1"),
        c("coef", "std_err")
    )
    colnames(results) <- apply(result_names, 1, paste, collapse = ".")

    dplyr::as_tibble(results) |>
        dplyr::mutate(dgp = !!setting_number) |>
        tidyr::pivot_longer(
            -dgp,
            names_to = c("estimator", "estimand", ".value"),
            names_sep = "\\."
        ) |>
        dplyr::left_join(true_values, by = "estimand")
}

n_reps <- 100

# Setting 1: All arrows present
res1 <- run_simulation(n_reps, 1)

# Setting 2: No effect of S on T
res2 <- run_simulation(n_reps, 2, beta_s = 0)

# Setting 3: No effect of A on T or U on T
res3 <- run_simulation(
    n_reps,
    3,
    beta_s = 0,
    beta_a = 0,
    beta_wa = 0,
    beta_u = 0
)

# Setting 4: No effect of A on T or U on T or T on Y
res4 <- run_simulation(
    n_reps,
    4,
    beta_s = 0,
    beta_a = 0,
    beta_wa = 0,
    beta_u = 0,
    gamma_t = 0,
    gamma_at = 0
)

# Setting 5: No effect of A on U, T on Y, or S on T
res5 <- run_simulation(
    n_reps,
    5,
    alpha_a = 0,
    alpha_wa = 0,
    beta_s = 0,
    gamma_t = 0,
    gamma_at = 0
)

# Setting 6: No effect of U on T or T on Y
res6 <- run_simulation(
    n_reps,
    6,
    beta_s = 0,
    beta_u = 0,
    gamma_t = 0,
    gamma_at = 0,
)

# Setting 7: No effect of U on Y or T on Y
res7 <- run_simulation(
    n_reps,
    7,
    beta_s = 0,
    gamma_u = 0,
    gamma_t = 0,
    gamma_at = 0,
)

results_summary <- dplyr::bind_rows(list(
    res1,
    res2,
    res3,
    res4,
    res5,
    res6,
    res7
)) |>
    dplyr::mutate(
        bias = coef - true_value,
        coverage = abs(bias) < 1.959964 * std_err,
    ) |>
    dplyr::group_by(dgp, estimator, estimand) |>
    dplyr::summarise(
        mean_abs_err = mean(abs(bias)),
        rmse = mean(bias^2),
        bias = mean(bias),
        coverage = mean(coverage),
        .groups = "keep"
    )

save_path <- file.path(data_dir, "simulation_results.parquet")
arrow::write_parquet(results_summary, save_path)
