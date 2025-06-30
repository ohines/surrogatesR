# Surrogates R

Code to accompany paper on surrogate modelling using Generalized Linear Models (GLMs).

## Installation

Option 1: Clone the repository and install using `devtools` in an R session.

```R
devtools::install(".")
```

## Example Usage

In this example, we simulate data from two studies and estimate the sample average treatment effect (SATE) in study 1 using regression adjustment (RA) with and without surrogates.

```R
library(surrogatesR)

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
df <- data.frame(S, W, A, TT, Y)

# Our goal is to estimate the SATE in study 1
# SATE: E[CATE|S=1]

# Method 1: Regression Adjustment (RA) using outcome model
ate1_ra <- teffects(
    exposure.formula = A ~ 1, # GLM 'formula' for treatment
    outcome.formula = Y ~ W, # GLM formula for outcome
    outcome.indicator = (S == 0), # Outcome is observed in study 0
    sample.indicator = (S == 1), # Sample of interest is study 1
    data = df,
    method = "RA-outcome"
)
# Output gives estimate and standard error of the SATE in study 1
#
# Call:
# teffects(exposure.formula = A ~ 1, outcome.formula = Y ~ W, data = df,
#     sample.indicator = (S == 1), outcome.indicator = (S == 0),
#     method = "RA-outcome")

# Fitting Method:          RA-outcome
# Exposure GLM family:     none
# Outcome  GLM family:     gaussian

# Treatment Effects:
#     Estimate Std.Error Wald.value  Wald.pval
# ATE 7.379479  0.361134    417.557 < 2.22e-16 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Method 2: Regression Adjustment (RA) using surrogates
ate1_surr <- teffects(
    exposure.formula = A ~ 1,
    outcome.formula = ~W, # GLM formula for outcome - no longer needs Y
    surrogate.formula = Y ~ TT * W, # GLM formula for Y with surrogates
    outcome.indicator = (S == 0),
    sample.indicator = (S == 1),
    data = df,
    method = "RA-surrogate-unpooled"
)

# Method 3: Regression Adjustment (RA) using surrogates with pooling
# Pooling means that in the second stage regression we use both studies
ate1_pool <- teffects(
    exposure.formula = A ~ 1,
    outcome.formula = ~W,
    surrogate.formula = Y ~ TT * W,
    outcome.indicator = (S == 0),
    sample.indicator = (S == 1),
    data = df,
    method = "RA-surrogate-pooled"
)

# Orcacle ATE as if Y was observed in study 1
ate1_oracle <- teffects(
    exposure.formula = A ~ 1,
    outcome.formula = Y ~ W,
    outcome.indicator = (S == 1), # Fit outcome model in study 1
    sample.indicator = (S == 1),
    data = df,
    method = "RA-outcome"
)

# Compare estimates
ate1_ra$coefs
# 7.379479

ate1_surr$coefs
# 7.818689

ate1_pool$coefs
# 8.009896

ate1_oracle$coefs
# 7.985395
```
