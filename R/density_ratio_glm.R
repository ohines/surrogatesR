#' Density Ratio Generalized Linear Model
#'
#' Fits a generalized linear model (GLM) for the density ratio.
#' The user provides vectors of numerator and denominator weights.
#' These should be constructed such that weighted averages of the
#' data using the numerator (denominator) weights correspond to
#' empirical estimates of the mean under the numerator (denominator)
#' densities of the density ratio.
#'
#' @param formula A formula specifying the model to be fitted. The response variable is ignored.
#' @param numerator_weights A numeric vector of weights for the numerator. These weights
#'                         are used to adjust the contribution of each observation in the
#'                         numerator of the density ratio.
#' @param denominator_weights A numeric vector of weights for the denominator. These weights
#'                            adjust the contribution of each observation in the denominator
#'                            of the density ratio.
#' @param data A data frame containing the variables specified in the formula.
#' @param family A string naming the loss (Bregman divergence) used to fit the
#'               density ratio. One of `"negative-binomial"` (default),
#'               `"kullback-leibler"`, `"itakura-saito"` or `"least-squares"`.
#' @param link A string naming the link function, defined on the density ratio scale.
#'             One of `"identity"`, `"log"`, `"inverse"`, `"bose"` or `"softplus"`.
#'             If `NULL` (default), the canonical link for `family` is used.
#' @param normalize_weights Logical. If `TRUE` (default), the numerator and denominator
#'                          weights are each rescaled to have the same sum before
#'                          fitting. If `FALSE`, the weights are used as provided.
#' @param ... Additional arguments passed to [stats::glm()].
#'
#' @return An object of class `density_ratio_glm`, which is a list containing the fitted
#'         model and additional information. This object can be used for further analysis
#'         and predictions.
#'
#' @examples
#' # Example usage with random data
#' set.seed(42)
#' n <- 100
#' df <- data.frame(y = rbinom(n, 1, 0.5), x1 = rnorm(n), x2 = rnorm(n))
#' numerator_w <- runif(n, 0.8, 1.2)
#' denominator_w <- runif(n, 0.8, 1.2)
#' model <- density_ratio_glm(
#'     formula = ~ x1 + x2,
#'     numerator_weights = numerator_w,
#'     denominator_weights = denominator_w,
#'     data = df
#' )
#' summary(model)
#'
#' # Response predictions correspond to the density ratio estimates.
#' predict(model, type = "response")
#'
#' @importFrom stats glm glm.fit
#' @importFrom rlang current_env
#' @export
density_ratio_glm <- function(
    formula,
    data,
    family = "negative-binomial",
    link = NULL,
    numerator_weights = NULL,
    denominator_weights = NULL,
    normalize_weights = TRUE,
    ...
) {
    # Reset the formula environment to avoid scoping issues
    environment(formula) <- rlang::current_env()

    n_obs <- nrow(data)

    if (is.null(numerator_weights) && is.null(denominator_weights)) {
        stop(
            "'numerator_weights' and 'denominator_weights' are both not provided."
        )
    }

    if (is.null(numerator_weights)) {
        numerator_weights <- rep.int(1, n_obs)
    }
    if (is.null(denominator_weights)) {
        denominator_weights <- rep.int(1, n_obs)
    }

    if (normalize_weights) {
        # normalize weights
        w_numerator <- n_obs / sum(numerator_weights) / 2
        w_denominator <- n_obs / sum(denominator_weights) / 2

        nwt <- numerator_weights * w_numerator
        dwt <- denominator_weights * w_denominator

        augmented_weights <- nwt + dwt
        augmented_outcome <- ifelse(
            augmented_weights == 0,
            0,
            nwt / augmented_weights
        )
    } else {
        w <- numerator_weights + denominator_weights
        augmented_weights <- w / 2
        augmented_outcome <- ifelse(
            augmented_weights == 0,
            0,
            numerator_weights / w
        )
    }

    if ("augmented_outcome___" %in% colnames(data)) {
        stop(
            "data already contains column: 'augmented_outcome___'. Remove it first."
        )
    }
    formula <- stats::update.formula(formula, augmented_outcome___ ~ .)
    data$augmented_outcome___ <- augmented_outcome

    model <- stats::glm(
        formula = formula,
        family = density_ratio_family(family = family, link = link),
        data = data,
        weights = augmented_weights,
        ...
    )
    model$call <- match.call(expand.dots = FALSE)
    class(model) <- c("density_ratio_glm", class(model))
    model
}


#' @export
predict.density_ratio_glm <- function(
    object,
    newdata = NULL,
    type = "response",
    na.action = na.pass,
    ...
) {
    pred_type <- type
    if (type == "probability") {
        pred_type <- "response"
    } else if (type == "response") {
        pred_type <- "link"
    }
    preds <- stats::predict.glm(
        object = object,
        newdata = newdata,
        type = pred_type,
        na.action = na.action,
        ...
    )
    if (type == "response") {
        preds <- object$family$density.linkinv(preds)
    }
    preds
}


#' @export
density_ratio_family <- function(
    family = "negative-binomial",
    link = NULL,
    sharpness = 1
) {
    # Canonical link defined so that
    # F'{g(t)} = t
    # or
    # F'{g(t)} = -t
    # which ever is more convenient.
    # Usually the more convenient one is the one
    # which requires the linear predictor to be nonnegative.
    canonical_links <- list(
        `least-squares` = "identity",
        `kullback-leibler` = "log",
        `itakura-saito` = "inverse",
        `negative-binomial` = "bose"
    )
    if (is.null(link)) {
        link <- canonical_links[[family]]
    }

    finite_non_negative <- function(eta) {
        all(is.finite(eta)) && all(eta > 0)
    }

    # Link is named on the density scale
    # density = density.linkinv(eta)
    # then map to the probability scale
    # p = density / (1 + density)
    # to obtain the function
    # p = linkinv(eta)
    # take its inverse and derivative to obtain
    # eta = linkfun(p)
    # d_p/d_eta = mu.eta(eta)
    if (link == "identity") {
        linkstats <- list(
            density.linkinv = identity,
            linkinv = function(eta) eta / (1 + eta),
            linkfun = function(p) p / (1 - p),
            mu.eta = function(eta) (1 + eta)^(-2),
            density.eta = function(eta) rep.int(1, length(eta)),
            valideta = finite_non_negative
        )
    } else if (link == "softplus") {
        qb <- stats::quasibinomial()
        softplus <- function(x) {
            log1p(exp(x))
        }
        linkstats <- list(
            density.linkinv = function(eta) {
                softplus(sharpness * eta) / sharpness
            },
            linkinv = function(eta) {
                dr <- softplus(sharpness * eta) / sharpness
                dr / (1 + dr)
            },
            linkfun = function(p) {
                dr <- p / (1 - p)
                log(expm1(sharpness * dr)) / sharpness
            },
            mu.eta = function(eta) {
                density <- softplus(sharpness * eta) / sharpness
                # use sigmoid function from stats
                qb$linkinv(sharpness * eta) / (density + 1)^2
            },
            density.eta = function(eta) qb$linkinv(sharpness * eta),
            valideta = NULL
        )
    } else if (link == "log") {
        # Use efficient implementations from R.
        qb <- stats::quasibinomial()
        linkstats <- list(
            density.linkinv = exp,
            linkinv = qb$linkinv,
            linkfun = qb$linkfun,
            mu.eta = qb$mu.eta,
            density.eta = exp,
            valideta = qb$valideta
        )
    } else if (link == "bose") {
        linkstats <- list(
            # Bose-Einstein occupancy function
            density.linkinv = function(eta) 1 / expm1(eta),
            linkinv = function(eta) exp(-eta),
            linkfun = function(p) -log(p),
            mu.eta = function(eta) -exp(-eta),
            density.eta = function(eta) -exp(eta) / expm1(eta)^2,
            valideta = finite_non_negative
        )
    } else if (link == "inverse") {
        linkstats <- list(
            density.linkinv = function(eta) 1 / eta,
            linkinv = function(eta) 1 / (1 + eta),
            linkfun = function(p) (1 / p) - 1,
            mu.eta = function(eta) -(1 + eta)^(-2),
            density.eta = function(eta) -eta^(-2),
            valideta = finite_non_negative
        )
    } else {
        stop(paste0("link: ", link, " not recognized."))
    }

    # Variance function on the probability scale is obtained as
    # V(p) = (1 - p)^3 / F''(p / (1 - p))
    # where F'' is the second deriv of the Bregman generating function F.
    if (family == "negative-binomial") {
        qb <- stats::quasibinomial()
        familystats <- list(variance = qb$variance, dev.resids = qb$dev.resids)
    } else if (family == "kullback-leibler") {
        familystats <- list(
            variance = function(p) p * (1 - p)^2,
            dev.resids = function(y, mu, wt) {
                odds <- mu / (1 - mu)
                dev <- odds * (1 - y) - y * log(odds)
                2 * wt * dev
            }
        )
    } else if (family == "itakura-saito") {
        familystats <- list(
            variance = function(p) p^2 * (1 - p),
            dev.resids = function(y, mu, wt) {
                neg_odds <- (1 - mu) / mu
                dev <- y * neg_odds - (1 - y) * log(neg_odds)
                2 * wt * dev
            }
        )
    } else if (family == "least-squares") {
        familystats <- list(
            variance = function(p) (1 - p)^3,
            dev.resids = function(y, mu, wt) {
                dev <- mu * (2 * (y - mu) + mu * (1 - y)) / (1 - mu)^2 / 2
                2 * wt * dev
            }
        )
    } else {
        stop(paste0("family: ", family, " not recognized."))
    }
    structure(
        list(
            family = family,
            link = link,
            linkfun = linkstats$linkfun,
            linkinv = linkstats$linkinv,
            mu.eta = linkstats$mu.eta,
            density.eta = linkstats$density.eta,
            valideta = linkstats$valideta,
            density.linkinv = linkstats$density.linkinv,
            variance = familystats$variance,
            dev.resids = familystats$dev.resids,
            initialize = expression({
                # uninformative initialization
                n <- rep.int(1, nobs)
                mustart <- rep(0.5, nobs)
            }),
            validmu = function(mu) all(is.finite(mu)) && all(0 < mu & mu < 1),
            dispersion = NA_real_,
            aic = function(y, n, mu, wt, dev) NA
        ),
        class = "family"
    )
}
