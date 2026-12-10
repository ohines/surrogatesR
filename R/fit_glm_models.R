#' @title Influence for GLM
#' @description This function calculates influence functions for a generalized linear model. Assumes canonical link.
#' @param model A fitted GLM object, fitted with x=True.
#' @return A list containing influence function values and other relevant information.
#' @export
influence_glm <- function(model) {
    # Extract the non-aliased columns via QR pivoting, following summary.glm.
    # When columns are linearly dependent, glm drops some; the pivot reorders
    # columns so the first p correspond to the non-aliased coefficients.
    n <- NROW(model$y)
    p <- model$rank
    p1 <- 1L:p

    if (is.list(model$x)) {
        stop(
            "Model x is a list, cannot compute influence. Make sure to set x=TRUE when fitting the model."
        )
    }

    x <- model$x[, model$qr$pivot[p1], drop = FALSE]

    m <- x * model$prior.weights * (model$y - model$fitted.values)
    xtx_inv <- n * chol2inv(model$qr$qr[p1, p1, drop = FALSE])
    influence <- m %*% xtx_inv

    colnames(influence) <- colnames(x)
    colnames(xtx_inv) <- rownames(xtx_inv) <- colnames(x)

    list(influence = influence, x = x, xtx_inv = xtx_inv, scores = m)
}


#' @title Influence for Two-Stage Models
#' @description This function calculates influence functions for two-stage models using the fitted outcomes from the first stage.
#' @param model A fitted outcome model from the second stage.
#' @param results A list containing models from the first stage.
#' @param outcomes A data frame of fitted values from the first stage.
#' @param data A data frame containing the original data.
#' @return A list containing influence functions values for the two-stage model.
#' @export
influence_two_stage <- function(model, results, outcomes = NULL, data = NULL) {
    # model: a fit_model result (second stage)
    # results: an augment_and_regress result (first stage models)
    # outcomes: fitted_values output matching observations to first-stage models

    if (is.null(outcomes)) {
        if (is.null(data)) {
            stop("Either outcomes or data must be provided")
        }
        outcomes <- fitted_values(data, results)
    }

    wt <- outcomes$d_mu_d_eta * model$prior.weights
    n <- length(model$fitted.values)

    # Extract pre-computed influences from fit_model results
    influences <- lapply(results$models, function(m) {
        list(influence = m$outcome$influence, x = m$outcome$x)
    })

    get_correction <- function(model_number) {
        active <- outcomes$model_number == model_number

        first_stage_if <- influences[[model_number]]
        x1 <- first_stage_if$x
        x2 <- model$x

        x1_t_x2 <- crossprod(x1, x2 * (wt * active)) / n

        first_stage_if$influence %*% (x1_t_x2 %*% model$xtx_inv)
    }

    corrections <- seq_along(results$models) |> lapply(get_correction)
    influence <- Reduce(`+`, corrections, model$influence)

    colnames(influence) <- colnames(model$influence)

    list(
        influence = influence,
        x = model$x,
        first_stage_influences = influences
    )
}


#' @title Fit Model with Optional Density Ratio
#' @description Fits a GLM outcome model and optionally a density ratio model.
#' The outcome model is fit using \code{weights}. If a density ratio formula is
#' provided, a density ratio model is also fit using \code{dr_numerator_weights}
#' as the numerator and \code{weights} as the denominator.
#' @param formula A formula for the outcome model.
#' @param family A family object for the outcome GLM.
#' @param data A data frame.
#' @param weights Observation weights for the outcome model (also the DR denominator).
#' @param dr_formula Optional formula for the density ratio model.
#' @param dr_numerator_weights Optional numerator weights for the density ratio.
#' @param ... Ignored. Present so that all fitting methods share one interface.
#' @return A list containing outcome model results and optionally density ratio results.
#' @export
fit_glm <- function(
    formula,
    family,
    data,
    weights,
    dr_formula = NULL,
    dr_numerator_weights = NULL,
    ...
) {
    environment(formula) <- rlang::current_env()

    # glm() evaluates `weights` inside `data` before looking in the formula
    # environment, so a data column named "weights" would silently replace the
    # argument. Store the weights in the data under a reserved name instead.
    if ("weights___" %in% colnames(data)) {
        stop("data already contains column: 'weights___'. Remove it first.")
    }
    model_data <- data
    model_data$weights___ <- weights

    model <- stats::glm(
        formula,
        family = family,
        data = model_data,
        weights = weights___,
        na.action = stats::na.pass,
        x = TRUE,
        y = TRUE
    )

    dlink <- family$mu.eta
    influences <- influence_glm(model)

    outcome <- list(
        fitted.values = model$fitted.values,
        d_mu_d_eta = dlink(model$linear.predictor),
        influence = influences$influence,
        x = influences$x,
        xtx_inv = influences$xtx_inv,
        y = model$y,
        residual = model$y - model$fitted.values,
        prior.weights = model$prior.weights
    )

    dr <- NULL
    if (!is.null(dr_formula)) {
        dr <- fit_dr_model(dr_formula, data, dr_numerator_weights, weights)
    }

    list(outcome = outcome, dr = dr)
}

#' @title Fit Density Ratio Model via GLM
#' @description Fits a density ratio model with \code{\link{density_ratio_glm}}
#' (negative-binomial loss, log link) and returns the fitted density ratios
#' together with the quantities needed for influence function calculations.
#' @param formula A formula specifying the covariates (response is ignored).
#' @param data A data frame.
#' @param numerator_weights Numerator weights for the density ratio.
#' @param denominator_weights Denominator weights for the density ratio.
#' @return A list with the fitted density ratios (\code{fitted.values}), their
#' derivative with respect to the linear predictor (\code{d_dr_d_eta}), the
#' influence function and design matrix of the fitted model (\code{influence},
#' \code{x}), and the raw and normalized denominator weights.
#' @export
fit_dr_model <- function(
    formula,
    data,
    numerator_weights,
    denominator_weights
) {
    environment(formula) <- rlang::current_env()

    model <- surrogatesR::density_ratio_glm(
        formula,
        family = "negative-binomial",
        link = "log",
        data = data,
        numerator_weights = numerator_weights,
        denominator_weights = denominator_weights,
        na.action = stats::na.pass,
        x = TRUE,
        y = TRUE
    )

    dlink <- model$family$density.eta
    link <- model$family$density.linkinv
    influences <- influence_glm(model)

    list(
        fitted.values = link(model$linear.predictor),
        d_dr_d_eta = dlink(model$linear.predictor),
        influence = influences$influence,
        x = influences$x,
        denominator_weights = denominator_weights,
        normalized_denominator_weights = denominator_weights /
            sum(denominator_weights)
    )
}


#' @title Fit Outcome Model Two-Stage
#' @description This function fits a two-stage model using a surrogate variable and an outcome variable.
#' @param surrogate_formula A formula for the surrogate model.
#' @param outcome_formula A formula for the outcome model.
#' @param family A family object specifying the error distribution and link function.
#' @param data A data frame containing the variables specified in the formulas.
#' @param indicator_columns A data frame containing columns and their corresponding indicator names.
#' @param surrogate_weights Optional weights for the surrogate model.
#' @param outcome_weights Optional weights for the outcome model.
#' @param propagate_outcomes A logical indicating whether to propogate observed outcomes from stage one into the fitted values.
#' @param surrogate_dr_formula Optional DR formula for stage 1.
#' @param outcome_dr_formula Optional DR formula for stage 2.
#' @param dr_numerator_weights Optional DR numerator weights.
#' @param ... Ignored. Present so that all fitting methods share one interface.
#' @return A list containing fitted values, derivatives, and influence measures for the two-stage model.
#' @export
fit_glm_two_stage <- function(
    surrogate_formula,
    outcome_formula,
    family,
    data,
    indicator_columns,
    surrogate_weights = NULL,
    outcome_weights = NULL,
    propagate_outcomes = FALSE,
    surrogate_dr_formula = NULL,
    outcome_dr_formula = NULL,
    dr_numerator_weights = NULL,
    ...
) {
    # Two stage fitting:
    # Stage 1 (Surrogate model): Model for each surrogate pattern
    # Stage 2 (Outcome model): Model for outcome using predictions from stage 1
    # Optionally also fits density ratio models for AIPW correction

    # Reset the formula environments to avoid scoping issues
    environment(surrogate_formula) <- rlang::current_env()
    environment(outcome_formula) <- rlang::current_env()

    check_weights <- function(w, name) {
        if (!is.null(w) && sum(w) == 0) stop(paste("All", name, "are zero"))
    }
    check_weights(outcome_weights, "outcome weights")
    check_weights(surrogate_weights, "surrogate weights")

    # Response column name (used for propagating outcomes and extracting true Y)
    y_col <- all.vars(surrogate_formula)[attr(
        terms(surrogate_formula),
        "response"
    )]

    # First stage: fit surrogate models (and optionally DR models) per pattern.
    # First-stage DR numerator is the second-stage (B=1) sample, so the per-pattern
    # DR estimates beta_r = p_{T_r,X|B=1,R=r} / p_{T_r,X|A_r=1}.
    surrogate_models <- augment_and_regress(
        formula = surrogate_formula,
        family = family,
        data = data,
        indicator_columns = indicator_columns,
        weights = surrogate_weights,
        dr_formula = surrogate_dr_formula,
        dr_numerator_weights = outcome_weights
    )

    # Extract per-pattern DR influences (NULL if no DR was fit)
    first_stage_dr_influences <- surrogate_models$models |>
        lapply(function(m) {
            if (is.null(m$dr)) {
                return(NULL)
            }
            list(influence = m$dr$influence, x = m$dr$x)
        })

    outcomes <- fitted_values(data, surrogate_models)

    if ("predicted__outcome__" %in% colnames(data)) {
        stop(
            "data already contains 'predicted__outcome__' column. Please remove it first."
        )
    }

    if (propagate_outcomes) {
        has_outcome <- surrogate_weights > 0
        outcomes$fitted.values <- ifelse(
            has_outcome,
            data[[y_col]],
            outcomes$fitted.values
        )
        outcomes$model_number <- ifelse(has_outcome, 0, outcomes$model_number)
    }

    # Second stage: fit outcome model on surrogate-predicted outcomes
    data$predicted__outcome__ <- outcomes$fitted.values
    outcome_formula <- stats::update.formula(
        outcome_formula,
        predicted__outcome__ ~ .
    )

    second_stage <- fit_glm(
        outcome_formula,
        family = family,
        data = data,
        weights = outcome_weights,
        dr_formula = outcome_dr_formula,
        dr_numerator_weights = dr_numerator_weights
    )

    outcome_influences <- influence_two_stage(
        second_stage$outcome,
        surrogate_models,
        outcomes
    )

    outcome_model <- list(
        fitted.values = second_stage$outcome$fitted.values,
        d_mu_d_eta = second_stage$outcome$d_mu_d_eta,
        influence = outcome_influences$influence,
        first_stage_influences = outcome_influences$first_stage_influences,
        first_stage_dr_influences = first_stage_dr_influences,
        x = outcome_influences$x,
        y = data[[y_col]],
        residual = second_stage$outcome$residual,
        surrogate_outcomes = outcomes
    )

    list(
        outcome = outcome_model,
        dr = second_stage$dr,
        surrogate_models = surrogate_models$models
    )
}
