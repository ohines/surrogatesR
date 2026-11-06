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
    expect_equal(unname(ate$coefs), 7.680694, tolerance = TOLERANCE)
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
    expect_equal(unname(ate$coefs), 7.989709, tolerance = TOLERANCE)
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
