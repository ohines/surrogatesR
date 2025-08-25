safe_xtx_inv <- function(qr) {
    # Compute (X'WX)^-1 from the QR decomposition of X
    # If some columns of X are zero, then return a partial inverse
    # with zeros in the problematic entries
    non_zero <- colMeans(qr) != 0
    if (all(non_zero)) {
        return(chol2inv(qr))
    }

    d <- length(non_zero)
    non_zero_cols <- which(non_zero)
    inv <- chol2inv(qr[, non_zero_cols])
    out <- matrix(0, ncol = d, nrow = d)
    out[non_zero_cols, non_zero_cols] <- inv
    out
}

#' @export
safe_glm_predict <- function(object, newdata = NULL) {
    # GLM prediction that ignores NA coefficients
    non_na_coefs <- which(!is.na(object$coefficients))
    newdata[, non_na_coefs] %*% object$coefficients[non_na_coefs]
}

#' @export
score <- function(x, object, non_zero_x = NULL) {
    # Compute GLM Score: X * W * (Y - mu)
    # Account for possible rows with zero weight fitting by returning 0
    if (is.null(non_zero_x)) {
        x_obj <- x
    } else {
        x_obj <- x[non_zero_x, ]
    }
    out <- (x_obj * object$prior.weights * (object$y - object$fitted.values))

    if (is.null(non_zero_x)) {
        return(out)
    }

    full_out <- matrix(0, nrow = NROW(x), ncol = NCOL(x))
    full_out[non_zero_x, ] <- out
    full_out
}

#' @export
influence_glm <- function(object, x = object$x, non_zero_x = NULL) {
    xtx_inv <- NROW(x) * safe_xtx_inv(object$qr$qr)
    score(x, object, non_zero_x) %*% xtx_inv
}

#' @export
influence_glm_two_stage <- function(
    object1,
    object2,
    x1 = object1$x1,
    x2 = object2$x2,
    non_zero_x1 = NULL,
    non_zero_x2 = NULL
) {
    n <- NROW(x1)

    # two stage regression where object 2 is fitted on predictions from object 1
    # returns influence function for coefficients of object 2
    m1 <- score(x1, object1, non_zero_x1)
    m2 <- score(x2, object2, non_zero_x2)

    x1_t_x1_inv <- n * safe_xtx_inv(object1$qr$qr)
    x2_t_x2_inv <- n * safe_xtx_inv(object2$qr$qr)

    linear_predictor1 <- safe_glm_predict(object1, x1)
    d_mu_d_eta1 <- object1$family$mu.eta(linear_predictor1)

    if (!is.null(non_zero_x2)) {
        prior_weight2 <- rep(0, length(non_zero_x2))
        prior_weight2[non_zero_x2] <- object2$prior.weights
    } else {
        prior_weight2 <- object2$prior.weights
    }

    wt <- d_mu_d_eta1 * prior_weight2
    wt_non_zero <- wt > 0
    x1_t_x2 <- crossprod(
        x1[wt_non_zero, ],
        x2[wt_non_zero, ] * wt[wt_non_zero]
    ) /
        n
    (m2 %*% x2_t_x2_inv) + (m1 %*% (x1_t_x1_inv %*% x1_t_x2 %*% x2_t_x2_inv))
}

#' @export
fit_outcome_model <- function(y, X, family, weights) {
    weights_non_zero <- weights > 0
    model <- stats::glm.fit(
        X[weights_non_zero, ],
        y[weights_non_zero],
        family = family,
        weights = weights[weights_non_zero]
    )
    linear_predictor <- safe_glm_predict(model, X)
    preds <- family$linkinv(linear_predictor)
    d_mu_d_eta <- family$mu.eta(linear_predictor)
    list(
        fitted.values = preds,
        d_mu_d_eta = d_mu_d_eta,
        coef_influences = influence_glm(model, X, weights_non_zero)
    )
}

#' @export
fit_outcome_model_two_stage <- function(
    y,
    X1,
    X2,
    family,
    weights1 = NULL,
    weights2 = NULL
) {
    weights1_non_zero <- weights1 > 0
    model1 <- stats::glm.fit(
        X1[weights1_non_zero, ],
        y[weights1_non_zero],
        family = family,
        weights = weights1[weights1_non_zero]
    )

    linear_predictor1 <- safe_glm_predict(model1, newdata = X1)
    preds1 <- family$linkinv(linear_predictor1)

    weights2_non_zero <- weights2 > 0 & weights1_non_zero
    model2 <- stats::glm.fit(
        X2[weights2_non_zero, ],
        preds1[weights2_non_zero],
        family = family,
        weights = weights2[weights2_non_zero]
    )
    linear_predictor2 <- safe_glm_predict(model2, X2)
    preds2 <- family$linkinv(linear_predictor2)
    d_mu_d_eta <- family$mu.eta(linear_predictor2)

    list(
        fitted.values = preds2,
        d_mu_d_eta = d_mu_d_eta,
        coef_influences = influence_glm_two_stage(
            model1,
            model2,
            X1,
            X2,
            weights1_non_zero,
            weights2_non_zero
        )
    )
}

# First stage: fit y ~ Xt
# Second stage: fit preds ~ Xy
# or just fit y ~ Xy if Xt is NULL
#' @export
fit_outcome_models <- function(
    y,
    a,
    Xy,
    Xt = NULL,
    family = gaussian(),
    weights_y = NULL,
    weights_t = NULL
) {
    if (!is.null(weights_y) && any(weights_y < 0)) {
        stop("negative weights not allowed")
    }
    if (is.null(weights_y)) {
        y_wt1 <- a
        y_wt0 <- 1 - a
    } else {
        y_wt1 <- weights_y * a
        y_wt0 <- weights_y * (1 - a)
    }
    if (sum(y_wt1) == 0) {
        stop("No outcome observations with treatment 1")
    }
    if (sum(y_wt0) == 0) {
        stop("No outcome observations with treatment 0")
    }

    if (is.null(Xt)) {
        mod1 <- fit_outcome_model(y, Xy, family, y_wt1)
        mod0 <- fit_outcome_model(y, Xy, family, y_wt0)
        return(list(outcome1_model = mod1, outcome0_model = mod0))
    }

    # Xt is not NULL, so we fit two-stage models
    if (!is.null(weights_t) && any(weights_t < 0)) {
        stop("negative weights not allowed")
    }
    if (is.null(weights_t)) {
        t_wt1 <- a
        t_wt0 <- 1 - a
    } else {
        t_wt1 <- weights_t * a
        t_wt0 <- weights_t * (1 - a)
    }
    if (sum(t_wt1) == 0) {
        stop("No surrogate observations with treatment 1")
    }
    if (sum(t_wt0) == 0) {
        stop("No surrogate observations with treatment 0")
    }

    mod1 <- fit_outcome_model_two_stage(y, Xt, Xy, family, t_wt1, y_wt1)
    mod0 <- fit_outcome_model_two_stage(y, Xt, Xy, family, t_wt0, y_wt0)
    list(outcome1_model = mod1, outcome0_model = mod0)
}

#' @export
combine_ra <- function(X, outcome0_model, outcome1_model, weights = NULL) {
    N <- NROW(X)
    if (!is.null(weights) && any(weights < 0)) {
        stop("negative weights not allowed")
    }
    if (is.null(weights)) {
        wt <- rep(1 / N, N)
    } else {
        wt <- as.vector(weights) / sum(weights)
    }

    Po1 <- outcome1_model$fitted.values
    Po0 <- outcome0_model$fitted.values

    Po1.mean <- sum(Po1 * wt)
    Po0.mean <- sum(Po0 * wt)

    xbar1 <- (outcome1_model$d_mu_d_eta * wt) %*% X
    xbar0 <- (outcome0_model$d_mu_d_eta * wt) %*% X

    if_beta1 <- outcome1_model$coef_influences
    if_beta0 <- outcome0_model$coef_influences

    IF1 <- (Po1 - Po1.mean) * wt * N + tcrossprod(if_beta1, xbar1)
    IF0 <- (Po0 - Po0.mean) * wt * N + tcrossprod(if_beta0, xbar0)

    treatement_effect <- Po1.mean - Po0.mean
    est_var <- sum((IF1 - IF0)^2) / N^2

    out <- list()
    out$coefs <- treatement_effect
    out$std.err <- sqrt(est_var)
    out$Wald <- treatement_effect^2 / est_var
    out$PO.means <- c(Po1 = Po1.mean, Po0 = Po0.mean)
    out$PO.std.err <- c(Po1 = sqrt(sum(IF1^2)) / N, Po0 = sqrt(sum(IF0^2)) / N)

    names(out$coef) <- names(out$std.err) <- names(out$Wald) <- "ATE"
    out
}

#' @export
fit_ra <- function(y, a, X, X2 = NULL, family = gaussian(), weights = NULL) {
    outcome_models <- fit_outcome_models(y, a, X, X2, family, weights)
    combine_ra(
        X,
        outcome_models$outcome0_model,
        outcome_models$outcome1_model,
        weights
    )
}

# outcome.model is a model for Y~X
# surrogate.model is an optional first stage model for Y~T+X
#'
#' @title Treatment Effect Estimation with Surrogate Variables
#'
#' @description This function estimates treatment effects using optional surrogate variables.
#' It supports various methods including pooled and unpooled surrogate models, as well as outcome regression.
#'
#' @param exposure.formula A formula for the exposure variable.
#' @param outcome.formula A formula for the outcome variable.
#' @param surrogate.formula A formula for the surrogate variable (optional).
#' @param data A data frame containing the variables specified in the formulas.
#' @param weights Optional weights for the observations.
#' @param sample.indicator A logical vector indicating which observations are in the estimation sample.
#' These are required to have surrogates when surrogate variables are used.
#' @param outcome.indicator A logical vector indicating observations for which the outcome is observed.
#' @param surrogate.indicator A logical vector indicating observations for which the surrogate is observed (optional).
#' @param method The method to use for estimation, either "RA-surrogate-pooled", "RA-surrogate-unpooled", or "RA-outcome".
#' @param outcome.family The family of the outcome variable, default is "gaussian".
#' @param treatment.effect The type of treatment effect to estimate, default is "ATE".
#' @param ... Additional arguments passed to the underlying functions.
#' @return An object of class "teffect" containing the estimated treatment effects and other relevant information.
#' @export
teffects <- function(
    exposure.formula,
    outcome.formula,
    surrogate.formula,
    data,
    weights,
    sample.indicator,
    outcome.indicator,
    surrogate.indicator,
    method = "RA-outcome",
    outcome.family = "gaussian",
    treatment.effect = "ATE",
    ...
) {
    mf <- match.call(expand.dots = FALSE)

    if (is.null(mf[["exposure.formula"]])) {
        stop("exposure.formula must be specified")
    }
    if (is.null(mf[["outcome.formula"]])) {
        stop("outcome.formula must be specified")
    }

    # Use model.frame to extract required data in the parent frame
    frame_call <- list(quote(stats::model.frame))
    frame_call$formula <- mf[["exposure.formula"]]
    frame_call$data <- mf[["data"]]
    frame_call$weights <- mf[["weights"]]
    frame_call$drop.unused.levels <- TRUE
    frame_call$na.action <- stats::na.pass
    frame <- eval(as.call(frame_call), parent.frame())
    A <- stats::model.response(frame, "any")
    weights <- as.vector(stats::model.weights(frame))
    Xa <- stats::model.matrix(attr(frame, "terms"), frame)

    frame_call$formula <- ~1
    frame_call$weights <- mf[["sample.indicator"]]
    frame <- eval(as.call(frame_call), parent.frame())
    sample.indicator <- stats::model.weights(frame)

    frame_call$formula <- mf[["outcome.formula"]]
    frame_call$weights <- mf[["outcome.indicator"]]
    frame <- eval(as.call(frame_call), parent.frame())
    outcome.indicator <- stats::model.weights(frame)
    Xy <- stats::model.matrix(attr(frame, "terms"), frame)

    if (is.null(mf[["surrogate.formula"]])) {
        Xt <- NULL
        surrogate.indicator <- NULL
        Y <- stats::model.response(frame, "any")
    } else {
        frame_call$formula <- mf[["surrogate.formula"]]
        frame_call$weights <- mf[["surrogate.indicator"]]
        frame <- eval(as.call(frame_call), parent.frame())
        surrogate.indicator <- stats::model.weights(frame)
        Xt <- stats::model.matrix(attr(frame, "terms"), frame)
        Y <- stats::model.response(frame, "any")
    }

    if (is.character(outcome.family)) {
        outcome.family <- get(
            outcome.family,
            mode = "function",
            envir = parent.frame()
        )
    }
    if (is.function(outcome.family)) {
        Ofam <- outcome.family()
    }
    ofam <- Ofam$family
    if (is.null(ofam)) {
        print(family)
        stop("'family' not recognized")
    }

    if (is.null(weights)) {
        weights <- rep(1, NROW(Y))
    } else if (is.numeric(weights) && any(weights < 0)) {
        stop("negative weights not allowed")
    }
    if (is.null(outcome.indicator)) {
        outcome.indicator <- !is.na(Y)
    }
    if (is.null(surrogate.indicator)) {
        surrogate.indicator <- rep(TRUE, NROW(Y))
    }
    if (is.null(sample.indicator)) {
        sample.indicator <- rep(TRUE, NROW(Y))
    }
    outcome.indicator <- as.logical(outcome.indicator)
    surrogate.indicator <- as.logical(surrogate.indicator)
    sample.indicator <- as.logical(sample.indicator)

    if (method %in% c("RA-surrogate-pooled", "RA-surrogate-unpooled")) {
        if (method == "RA-surrogate-pooled") {
            # second stage regression uses all observations with surrogates
            weights_y <- ifelse(surrogate.indicator, weights, 0)
        } else {
            # second stage regression uses only observations in the sample
            weights_y <- ifelse(sample.indicator, weights, 0)
        }
        outcome_models <- fit_outcome_models(
            Y,
            A,
            Xy,
            Xt,
            family = Ofam,
            weights_y = weights_y,
            weights_t = ifelse(
                surrogate.indicator & outcome.indicator,
                weights,
                0
            )
        )
        output <- combine_ra(
            Xy,
            outcome_models$outcome0_model,
            outcome_models$outcome1_model,
            weights = ifelse(sample.indicator, weights, 0)
        )
    } else if (method == "RA-outcome") {
        outcome_models <- fit_outcome_models(
            Y,
            A,
            Xy,
            family = Ofam,
            weights_y = ifelse(outcome.indicator, weights, 0),
        )
        output <- combine_ra(
            Xy,
            outcome_models$outcome0_model,
            outcome_models$outcome1_model,
            weights = ifelse(sample.indicator, weights, 0)
        )
    } else {
        stop("Method not recognized")
    }

    output$Method <- method
    output$call <- mf
    output$exposure.family <- "none"
    output$outcome.family <- ofam
    class(output) <- "teffect"
    output
}

#' @export
print.teffect <- function(x, ...) {
    cat(
        "\nCall:\n",
        paste(deparse(x$call), sep = "\n", collapse = "\n"),
        "\n\n",
        sep = ""
    )
    cat(
        "Fitting Method: \t",
        x$Method,
        "\nExposure GLM family:\t",
        x$exposure.family,
        "\nOutcome  GLM family:\t",
        x$outcome.family
    )
    cat("\n\nTreatment Effects:\n")
    df <- data.frame(
        Estimate = x$coef,
        Std.Error = x$std.err,
        Wald.value = x$Wald,
        Wald.pval = stats::pchisq(x$Wald, df = 1, lower.tail = FALSE)
    )
    stats::printCoefmat(
        df,
        digits = 6,
        signif.stars = TRUE,
        na.print = "NA",
        tst.ind = 3,
        P.values = TRUE,
        has.Pvalue = TRUE
    )
}
