#' @title Fit Ranger Model
#' @description Fits a ranger (random forest) outcome model with out-of-bag predictions,
#' and optionally a GLM-based density ratio model.
#' @param formula A formula for the outcome model.
#' @param family A family object (used to determine regression vs probability forest).
#' @param data A data frame.
#' @param weights Observation weights. Observations with zero weight are excluded from training.
#' @param dr_formula Optional formula for the density ratio model (always GLM-based).
#' @param dr_numerator_weights Optional numerator weights for the density ratio.
#' @param equal_case_weights Logical, default \code{FALSE}. Passed to
#'   \code{\link{fit_dr_ranger}} when a density ratio model is fitted.
#' @param ... Additional arguments passed to \code{ranger::ranger}.
#' @return A list with \code{outcome} and \code{dr} components.
#' @export
fit_ranger <- function(
    formula,
    family,
    data,
    weights,
    dr_formula = NULL,
    dr_numerator_weights = NULL,
    equal_case_weights = FALSE,
    ...
) {
    if (!requireNamespace("ranger", quietly = TRUE)) {
        stop(
            "Package 'ranger' is required when model_method='ranger'. ",
            "Install it with install.packages('ranger')."
        )
    }

    environment(formula) <- rlang::current_env()
    n <- nrow(data)
    train_idx <- which(weights > 0)
    non_train_idx <- which(weights == 0)

    # Build model frame to extract response
    mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
    y_all <- stats::model.response(mf)

    # Ranger does not handle interaction terms (e.g. TT:W) in formulas.
    # Extract unique base variables and build an additive formula.
    resp_name <- all.vars(formula)[1]
    predictor_vars <- all.vars(formula)[-1]
    ranger_formula <- stats::reformulate(predictor_vars, response = resp_name)

    # Map GLM family to ranger settings:
    # - binomial: probability forest (factor response, returns P(Y=1))
    # - quasibinomial: beta splitrule (continuous [0,1] response)
    # - gaussian/other: standard regression
    use_probability <- family$family == "binomial"
    use_beta <- family$family == "quasibinomial"

    train_data <- data[train_idx, , drop = FALSE]
    train_weights <- weights[train_idx]

    if (use_probability) {
        train_data[[resp_name]] <- factor(train_data[[resp_name]])
    }

    rf <- ranger::ranger(
        formula = ranger_formula,
        data = train_data,
        case.weights = train_weights,
        probability = use_probability,
        splitrule = if (use_beta) "beta" else "variance",
        ...
    )

    # Out-of-bag predictions for training observations
    fitted_vals <- rep(NA_real_, n)
    if (use_probability) {
        oob_preds <- rf$predictions[, 2]
    } else {
        oob_preds <- rf$predictions
    }

    if (any(is.na(oob_preds))) {
        num_na <- sum(is.na(oob_preds))
        stop(sprintf(
            "Some OOB ranger predictions (n=%d) are NA. This can occur in small samples (here n=%d) in which case some observations are in every tree.",
            num_na,
            length(train_idx)
        ))
    }
    fitted_vals[train_idx] <- oob_preds

    # Standard predictions for non-training observations
    if (length(non_train_idx) > 0) {
        pred <- predict(rf, data = data[non_train_idx, , drop = FALSE])
        if (use_probability) {
            fitted_vals[non_train_idx] <- pred$predictions[, 2]
        } else {
            fitted_vals[non_train_idx] <- pred$predictions
        }
    }

    # Residuals: NA outcomes get zero residual. Observations with missing Y
    # have zero DR denominator weight, so they don't contribute to corrections.
    residual <- y_all - fitted_vals
    residual[is.na(y_all)] <- 0

    outcome <- list(
        fitted.values = fitted_vals,
        d_mu_d_eta = rep(NA_real_, n),
        influence = NULL,
        x = NULL,
        xtx_inv = NULL,
        y = y_all,
        residual = residual,
        prior.weights = weights
    )

    # DR model via ranger beta regression
    dr <- NULL
    if (!is.null(dr_formula)) {
        dr <- fit_dr_ranger(
            dr_formula,
            data,
            dr_numerator_weights,
            weights,
            equal_case_weights = equal_case_weights,
            ...
        )
    }

    list(outcome = outcome, dr = dr)
}


#' @title Fit Ranger Two-Stage Model
#' @description Fits a two-stage model using ranger for both surrogate and outcome stages.
#' Influence functions are not computed for ranger models.
#' @param surrogate_formula A formula for the surrogate model.
#' @param outcome_formula A formula for the outcome model.
#' @param family A family object.
#' @param data A data frame.
#' @param indicator_columns A list with \code{column} and \code{indicator} character vectors.
#' @param surrogate_weights Optional weights for the surrogate model.
#' @param outcome_weights Optional weights for the outcome model.
#' @param propagate_outcomes Logical: propagate observed outcomes from stage one.
#' @param surrogate_dr_formula Optional DR formula for stage 1.
#' @param outcome_dr_formula Optional DR formula for stage 2.
#' @param dr_numerator_weights Optional DR numerator weights.
#' @param ... Additional arguments passed to \code{ranger::ranger}.
#' @return A list with \code{outcome} and \code{dr} components.
#' @export
fit_ranger_two_stage <- function(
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
    environment(surrogate_formula) <- rlang::current_env()
    environment(outcome_formula) <- rlang::current_env()

    check_weights <- function(w, name) {
        if (!is.null(w) && sum(w) == 0) stop(paste("All", name, "are zero"))
    }
    check_weights(outcome_weights, "outcome weights")
    check_weights(surrogate_weights, "surrogate weights")

    y_col <- all.vars(surrogate_formula)[attr(
        terms(surrogate_formula),
        "response"
    )]

    # First stage: fit ranger models per surrogate pattern.
    # First-stage DR numerator is the second-stage (B=1) sample.
    surrogate_models <- augment_and_regress(
        formula = surrogate_formula,
        family = family,
        data = data,
        indicator_columns = indicator_columns,
        weights = surrogate_weights,
        dr_formula = surrogate_dr_formula,
        dr_numerator_weights = outcome_weights,
        model_method = "ranger",
        ...
    )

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

    # Second stage: fit ranger on surrogate-predicted outcomes
    data$predicted__outcome__ <- outcomes$fitted.values
    outcome_formula <- stats::update.formula(
        outcome_formula,
        predicted__outcome__ ~ .
    )

    second_stage <- fit_ranger(
        outcome_formula,
        family = family,
        data = data,
        weights = outcome_weights,
        dr_formula = outcome_dr_formula,
        dr_numerator_weights = dr_numerator_weights,
        ...
    )

    outcome_model <- list(
        fitted.values = second_stage$outcome$fitted.values,
        d_mu_d_eta = NULL,
        influence = NULL,
        first_stage_influences = NULL,
        first_stage_dr_influences = NULL,
        x = NULL,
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


#' @title Fit Density Ratio Model via Ranger
#' @description Estimates density ratios using a ranger beta regression forest.
#' Constructs an augmented outcome p = w_num / (w_num + w_den) in [0,1] and fits
#' a beta-splitrule regression forest. The density ratio is recovered as p / (1 - p).
#' @param formula A formula specifying the covariates (response is ignored).
#' @param data A data frame.
#' @param numerator_weights Numerator weights for the density ratio.
#' @param denominator_weights Denominator weights for the density ratio.
#' @param equal_case_weights Logical, default \code{FALSE}. If \code{TRUE}, all
#'   training observations get equal case weights (uniform sampling) and the
#'   predicted odds are post-corrected by \code{sum(den)/sum(num)}. This avoids
#'   ranger's bootstrap putting high-weight observations in every tree.
#' @param ... Additional arguments passed to \code{ranger::ranger}.
#' @return A list with density ratio fitted values and weights.
#' @export
fit_dr_ranger <- function(
    formula,
    data,
    numerator_weights,
    denominator_weights,
    equal_case_weights = FALSE,
    ...
) {
    if (!requireNamespace("ranger", quietly = TRUE)) {
        stop(
            "Package 'ranger' is required when model_method='ranger'. ",
            "Install it with install.packages('ranger')."
        )
    }

    n <- nrow(data)

    # Augmented outcome: nwt / (nwt + dwt) on the rescaled scale, identical
    # under both equal_case_weights modes.
    w_numerator <- n / sum(numerator_weights) / 2
    w_denominator <- n / sum(denominator_weights) / 2
    nwt <- numerator_weights * w_numerator
    dwt <- denominator_weights * w_denominator
    augmented_weights <- nwt + dwt
    augmented_outcome <- ifelse(
        augmented_weights == 0,
        0.5, # neutral value for zero-weight observations
        nwt / augmented_weights
    )

    # Build additive formula with augmented outcome. The formula may be one-
    # sided (e.g. ~ TT + W); any response is ignored.
    predictor_vars <- all.vars(stats::delete.response(stats::terms(formula)))
    normalized_denominator_weights <- denominator_weights /
        sum(denominator_weights)

    if (length(predictor_vars) == 0) {
        # Intercept-only density ratio. The numerator and denominator weights are
        # rescaled to equal total mass, so the ratio is identically one.
        return(list(
            fitted.values = rep(1, n),
            d_dr_d_eta = rep(NA_real_, n),
            influence = NULL,
            x = NULL,
            denominator_weights = denominator_weights,
            normalized_denominator_weights = normalized_denominator_weights
        ))
    }
    data$dr_outcome___ <- augmented_outcome

    ranger_formula <- stats::reformulate(
        predictor_vars,
        response = "dr_outcome___"
    )

    train_idx <- which(augmented_weights > 0)
    non_train_idx <- which(augmented_weights == 0)
    train_data <- data[train_idx, , drop = FALSE]

    if (equal_case_weights) {
        train_weights <- NULL
        correction <- sum(denominator_weights) / sum(numerator_weights)
    } else {
        train_weights <- augmented_weights[train_idx]
        correction <- 1
    }

    rf <- ranger::ranger(
        formula = ranger_formula,
        data = train_data,
        case.weights = train_weights,
        splitrule = "beta",
        ...
    )

    # OOB predictions for training, predict for non-training
    p_hat <- rep(NA_real_, n)

    oob_preds <- rf$predictions
    if (any(is.na(oob_preds))) {
        num_na <- sum(is.na(oob_preds))
        stop(sprintf(
            "Some OOB ranger predictions (n=%d) are NA. This can occur in small samples (here n=%d) in which case some observations are in every tree.",
            num_na,
            length(train_idx)
        ))
    }
    p_hat[train_idx] <- oob_preds

    if (length(non_train_idx) > 0) {
        pred <- predict(rf, data = data[non_train_idx, , drop = FALSE])
        p_hat[non_train_idx] <- pred$predictions
    }

    # Convert probability to density ratio: dr = (p / (1 - p)) * correction.
    # The correction factor adjusts for the prior odds when training with
    # equal case weights (otherwise correction = 1).
    dr_fitted <- (p_hat / (1 - p_hat)) * correction

    list(
        fitted.values = dr_fitted,
        d_dr_d_eta = rep(NA_real_, n),
        influence = NULL,
        x = NULL,
        denominator_weights = denominator_weights,
        normalized_denominator_weights = normalized_denominator_weights
    )
}
