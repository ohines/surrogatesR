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
    expect_equal(ate$coefs, 7.379479, tolerance = TOLERANCE)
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
    expect_equal(ate$coefs, 7.915506, tolerance = TOLERANCE)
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
    expect_equal(ate$coefs, 8.098625, tolerance = TOLERANCE)
})
