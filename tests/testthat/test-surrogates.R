TOLERANCE <- 1e-6

# Simulate data
set.seed(123)

n0 <- 1000
n1 <- 1000
n <- n0 + n1

S <- c(rep(0, n0), rep(1, n1)) # Study indicator
W <- rnorm(n, 2 * S - 1) # Covariate
A <- rbinom(n, 1, plogis((2 * S - 1) * (1 + W))) # Treatment
TT <- rnorm(n, (S + W) + A * (1 + W)) # Surrogate
Y <- rnorm(n, (W + TT) + A * (1 + W + TT)) # Outcome
TT_indicator <- rbinom(n, 1, 0.9) # Surrogate indicator
Y_indicator <- as.numeric(S == 0) # Outcome indicator (only observed in study 0)
df <- data.frame(S, W, A, TT, Y, TT_indicator, Y_indicator)

surrogate.indicator.cols <- list(
    column = c("TT"),
    indicator = c("TT_indicator")
)
exposure.formula <- as.formula("A ~ 1")
outcome.formula <- as.formula("Y ~ W")
surrogate.formula <- as.formula("Y ~ TT * W")
sample.indicator <- S == 1 # sample of interest is study 1
outcome.indicator <- df$Y_indicator

# Our goal is to estimate the SATE in study 1
# Study ATE: E[CATE|S=1]

test_that("Regression Adjustment", {
    ate <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        data = df,
        method = "RA-outcome"
    )
    expect_equal(unname(ate$coefs), 7.379479, tolerance = TOLERANCE)
})

test_that("Regression Adjustment with surrogates", {
    ate <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "RA-surrogate-unpooled"
    )
    expect_equal(unname(ate$coefs), 7.915506, tolerance = TOLERANCE)
})

test_that("Regression Adjustment with surrogates and pooling", {
    ate <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "RA-surrogate-pooled"
    )
    expect_equal(unname(ate$coefs), 8.098625, tolerance = TOLERANCE)
})

# AIPW tests use A ~ W so the density ratio correction is non-trivial
exposure.formula.aipw <- as.formula("A ~ W")

test_that("AIPW", {
    ate <- teffects(
        exposure.formula = exposure.formula.aipw,
        outcome.formula = outcome.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        data = df,
        method = "AIPW-outcome"
    )
    expect_equal(unname(ate$coefs), 6.393207, tolerance = TOLERANCE)
})

test_that("AIPW with surrogates", {
    ate <- teffects(
        exposure.formula = exposure.formula.aipw,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "AIPW-surrogate-unpooled"
    )
    expect_equal(unname(ate$coefs), 7.768239, tolerance = TOLERANCE)
})

test_that("AIPW with surrogates and pooling", {
    ate <- teffects(
        exposure.formula = exposure.formula.aipw,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "AIPW-surrogate-pooled"
    )
    expect_equal(unname(ate$coefs), 7.957568, tolerance = TOLERANCE)
})

test_that("AIPW influence functions are centred (point estimate includes all corrections)", {
    for (method in c("AIPW-outcome", "AIPW-surrogate-unpooled", "AIPW-surrogate-pooled")) {
        for (delta in c(TRUE, FALSE)) {
            ate <- teffects(
                exposure.formula = exposure.formula.aipw,
                outcome.formula = outcome.formula,
                surrogate.formula = surrogate.formula,
                outcome.indicator = outcome.indicator,
                sample.indicator = sample.indicator,
                surrogate.indicator.cols = surrogate.indicator.cols,
                data = df,
                method = method,
                use_delta_method = delta
            )
            # The influence function of a one-step estimator has mean zero in-sample;
            # a non-zero mean indicates a correction term present in the influence
            # function but missing from the point estimate (or vice versa).
            expect_lt(abs(mean(ate$influence)) / sd(ate$influence), 1e-6)
        }
    }
})

test_that("First-stage density ratio includes the surrogates", {
    # Binary W makes the second-stage regression and both density ratios
    # saturated / log-linear, so only the first stage can be misspecified.
    # The first-stage model below omits a true 0.5 * TT^2 term.
    set.seed(322)
    n_half <- 2000
    n2 <- 2 * n_half
    S2 <- rep(0:1, each = n_half)
    W2 <- rbinom(n2, 1, 0.3 + 0.4 * S2)
    A2 <- rbinom(n2, 1, plogis((2 * S2 - 1) * (0.5 + W2)))
    TT2 <- rnorm(n2, S2 + W2 + A2 * (1 + W2))
    Y2 <- rnorm(n2, W2 + TT2 + 0.5 * TT2^2 + A2 * (1 + W2 + TT2))
    df2 <- data.frame(
        S = S2,
        W = W2,
        A = A2,
        TT = TT2,
        Y = Y2,
        TT_indicator = rbinom(n2, 1, 0.9)
    )
    fit <- function(surrogate.formula, method, ...) {
        teffects(
            exposure.formula = A ~ W,
            outcome.formula = Y ~ W,
            surrogate.formula = surrogate.formula,
            outcome.indicator = df2$S == 0,
            sample.indicator = df2$S == 1,
            surrogate.indicator.cols = surrogate.indicator.cols,
            data = df2,
            method = method,
            ...
        )
    }
    ra_correct <- fit(Y ~ TT + I(TT^2) + W, "RA-surrogate-unpooled")
    ra_misspec <- fit(Y ~ TT + W, "RA-surrogate-unpooled")
    aipw_default <- fit(Y ~ TT + W, "AIPW-surrogate-unpooled")
    aipw_w_only <- fit(
        Y ~ TT + W,
        "AIPW-surrogate-unpooled",
        surrogate.dr.formula = ~W
    )

    # The default first-stage density ratio formula is the union of the
    # exposure and surrogate terms, so it contains the surrogate.
    expect_setequal(
        attr(terms(aipw_default$surrogate.dr.formula), "term.labels"),
        c("W", "TT")
    )
    # The per-pattern density ratio design contains TT for the pattern where
    # TT is observed and aliases it out for the pattern where TT is missing.
    has_tt <- vapply(
        aipw_default$model1$surrogate_models,
        function(m) "TT" %in% colnames(m$dr$x),
        logical(1)
    )
    expect_equal(sort(has_tt), c(FALSE, TRUE))

    # With a W-only first-stage ratio and binary W, the corrections lie in the
    # column space of the regression designs, so AIPW collapses to RA exactly
    # and offers no protection against first-stage misspecification.
    expect_equal(
        unname(aipw_w_only$coefs),
        unname(ra_misspec$coefs),
        tolerance = 1e-8
    )

    # With the surrogate in the ratio, the correction removes most of the
    # first-stage misspecification bias (seeded check).
    bias_ra <- abs(unname(ra_misspec$coefs) - unname(ra_correct$coefs))
    bias_aipw <- abs(unname(aipw_default$coefs) - unname(ra_correct$coefs))
    expect_lt(bias_aipw, 0.5 * bias_ra)
})

test_that("Data columns named 'weights' or 'augmented_weights' do not shadow the estimation weights", {
    # glm() looks up its `weights` argument inside `data` first; previously a
    # column named "weights" replaced the arm/sample weights and produced an
    # ATE of exactly zero with no warning.
    df_shadow <- df
    df_shadow$weights <- runif(nrow(df_shadow))
    df_shadow$augmented_weights <- runif(nrow(df_shadow))
    for (method in c("RA-outcome", "AIPW-outcome", "AIPW-surrogate-unpooled")) {
        fit <- function(data) {
            teffects(
                exposure.formula = exposure.formula.aipw,
                outcome.formula = outcome.formula,
                surrogate.formula = surrogate.formula,
                outcome.indicator = outcome.indicator,
                sample.indicator = sample.indicator,
                surrogate.indicator.cols = surrogate.indicator.cols,
                data = data,
                method = method
            )
        }
        reference <- fit(df)
        shadowed <- fit(df_shadow)
        expect_equal(shadowed$coefs, reference$coefs)
        expect_equal(shadowed$std.err, reference$std.err)
    }

    # The reserved internal column names are refused with a clear message.
    df_reserved <- df
    df_reserved$weights___ <- 1
    expect_error(
        teffects(
            exposure.formula = exposure.formula,
            outcome.formula = outcome.formula,
            outcome.indicator = outcome.indicator,
            sample.indicator = sample.indicator,
            data = df_reserved,
            method = "RA-outcome"
        ),
        "weights___"
    )
})

# --- Ranger tests ---

test_that("Ranger: RA-outcome runs and returns finite estimate", {
    skip_if_not_installed("ranger")
    ate <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        data = df,
        method = "RA-outcome",
        model_method = "ranger",
        use_delta_method = FALSE,
        num.trees = 50
    )
    expect_true(is.finite(ate$coefs))
    expect_true(is.finite(ate$std.err))
})

test_that("Ranger: RA-surrogate-pooled runs and returns finite estimate", {
    skip_if_not_installed("ranger")
    ate <- teffects(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "RA-surrogate-pooled",
        model_method = "ranger",
        use_delta_method = FALSE,
        num.trees = 50
    )
    expect_true(is.finite(ate$coefs))
})

test_that("Ranger: AIPW-surrogate-unpooled runs with the default one-sided DR formula", {
    skip_if_not_installed("ranger")
    ate <- teffects(
        exposure.formula = exposure.formula.aipw,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        outcome.indicator = outcome.indicator,
        sample.indicator = sample.indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = "AIPW-surrogate-unpooled",
        model_method = "ranger",
        use_delta_method = FALSE,
        # Small, shallow forests on half-sample bootstraps keep this fast and
        # avoid NA out-of-bag predictions; the beta splitrule is slow otherwise.
        num.trees = 30,
        sample.fraction = 0.5,
        max.depth = 4,
        equal_case_weights = TRUE
    )
    expect_true(is.finite(ate$coefs))
    expect_setequal(
        attr(terms(ate$surrogate.dr.formula), "term.labels"),
        c("W", "TT", "W:TT")
    )
})

test_that("Ranger: use_delta_method=TRUE auto-downgrades with warning", {
    skip_if_not_installed("ranger")
    expect_warning(
        teffects(
            exposure.formula = exposure.formula,
            outcome.formula = outcome.formula,
            outcome.indicator = outcome.indicator,
            sample.indicator = sample.indicator,
            data = df,
            method = "RA-outcome",
            model_method = "ranger",
            use_delta_method = TRUE,
            num.trees = 50
        ),
        "Delta method is not supported with ranger"
    )
})
