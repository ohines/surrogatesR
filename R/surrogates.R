#' @title Augment and Regress
#' @description This function augments the data with indicator columns and fits a regression model for each pattern of indicators.
#' @param formula A formula specifying the model to be fitted.
#' @param family A family object specifying the error distribution and link function to be used in the model.
#' @param data A data frame containing the variables specified in the formula.
#' @param indicator_columns A data frame containing columns and their corresponding indicator names.
#' @param weights Optional observation weights.
#' @return A list containing the fitted models and the patterns of indicators.
#' @export
augment_and_regress <- function(
    formula,
    family,
    data,
    indicator_columns,
    weights = NULL
) {
    # Reset the formula environment to avoid scoping issues
    environment(formula) <- rlang::current_env()
    n_obs <- nrow(data)

    if (is.null(weights)) {
        weights <- rep(1, n_obs)
    }

    # We will use these models to generate surrogate predicted outcomes only for
    # the patterns that are observed in the data.
    # To avoid redundant computation, we select only these patterns.
    masking_patterns <- data |>
        dplyr::select(dplyr::all_of(unname(indicator_columns$indicator))) |>
        dplyr::distinct() |>
        data.frame()

    results <- list(
        models = vector("list", nrow(masking_patterns)),
        patterns = masking_patterns
    )

    # Loop over each masking pattern to augment data and fit a GLM
    for (i in seq_len(nrow(masking_patterns))) {
        data_aug <- data
        pattern_weights <- rep(1, n_obs)

        for (j in seq_len(ncol(masking_patterns))) {
            col_name <- indicator_columns$column[[j]]
            ind_name <- indicator_columns$indicator[[j]]

            if (masking_patterns[i, j] == 1) {
                pattern_weights <- ifelse(
                    data_aug[[ind_name]] == 1,
                    pattern_weights,
                    0
                )
            }

            if (masking_patterns[i, j] == 0) {
                data_aug[[col_name]] <- 0
                data_aug[[ind_name]] <- 0
            }
        }

        regression_weights <- ifelse(pattern_weights == 1, weights, 0)
        if (all(regression_weights == 0)) {
            # No data for this pattern, create a dummy model
            results$models[[i]] <- NULL
            next
        }

        results$models[[i]] <- stats::glm(
            formula,
            family = family,
            data = data_aug,
            weights = regression_weights,
            na.action = stats::na.pass,
            x = TRUE
        )
    }

    # prune empty models and patterns
    model_idx <- which(!sapply(results$models, is.null))
    results$models <- results$models[model_idx]
    results$patterns <- results$patterns[model_idx, , drop = FALSE]

    results
}


#' @title Fitted Values
#' @description This function computes fitted values from the models obtained from augment_and_regress.
#' @param data A data frame containing the original data.
#' @param results A list containing the models and patterns from augment_and_regress.
#' @return A data frame with fitted values and model indices.
#' @export
fitted_values <- function(data, results) {
    if ("model_number" %in% colnames(data)) {
        stop(
            "data already contains 'model_number' column. Please remove it first."
        )
    }
    if ("idx" %in% colnames(data)) {
        stop("data already contains 'idx' column. Please remove it first.")
    }

    get_fits <- function(model_number) {
        model <- results$models[[model_number]]
        dplyr::tibble(
            row.names = NULL,
            idx = seq_along(model$fitted.values),
            model_number = model_number,
            fitted.values = model$fitted.values,
            linear.predictor = model$linear.predictor,
            d_mu_d_eta = model$family$mu.eta(model$linear.predictor),
        )
    }

    df_results <- seq_along(results$models) |>
        lapply(get_fits) |>
        dplyr::bind_rows()

    key <- c("idx", "model_number")
    indicators <- colnames(results$patterns)

    data |>
        dplyr::select(dplyr::all_of(indicators)) |>
        dplyr::mutate(idx = dplyr::row_number()) |>
        dplyr::left_join(
            results$patterns |>
                dplyr::mutate(model_number = dplyr::row_number()),
            by = indicators
        ) |>
        dplyr::select(dplyr::all_of(key)) |>
        dplyr::left_join(df_results, by = key)
}


#' @title Influence for GLM
#' @description This function calculates influence functions for a generalized linear model. Assumes canonical link.
#' @param model A fitted GLM object, fitted with x=True.
#' @return A list containing influence function values and other relevant information.
#' @export
influence_glm <- function(model) {
    # Use pivot like in summary.glm
    # https://github.com/SurajGupta/r-source/blob/a28e609e72ed7c47f6ddfbb86c85279a0750f0b7/src/library/stats/R/glm.R#L666C21-L666C52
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
#' @param model A fitted GLM object from the second stage.
#' @param results A list containing models from the first stage.
#' @param outcomes A data frame of fitted values from the first stage.
#' @param data A data frame containing the original data.
#' @return A list containing influence functions values for the two-stage model.
#' @export
influence_two_stage <- function(model, results, outcomes = NULL, data = NULL) {
    # Model is obtained by regressing the predicted outcomes from stage 1
    # Stage 1 outcomes are the fitted values from augment_and_regress
    # These can be passed via the outcomes argument or computed using data

    # Influence function as if outcomes were known
    base_if <- influence_glm(model)

    if (is.null(outcomes)) {
        if (is.null(data)) {
            stop("Either outcomes or data must be provided")
        }
        outcomes <- fitted_values(data, results)
    }

    dlink <- model$family$mu.eta
    wt <- dlink(outcomes$linear.predictor) * model$prior.weights
    n <- NROW(model$y)

    influences <- results$models |> lapply(influence_glm)

    get_correction <- function(model_number) {
        active <- outcomes$model_number == model_number

        first_stage_if <- influences[[model_number]]
        x1 <- first_stage_if$x
        x2 <- base_if$x

        x1_t_x2 <- crossprod(x1, x2 * (wt * active)) / n

        first_stage_if$influence %*% (x1_t_x2 %*% base_if$xtx_inv)
    }

    corrections <- seq_along(results$models) |> lapply(get_correction)
    influence <- Reduce(`+`, corrections, base_if$influence)

    colnames(influence) <- colnames(base_if$influence)

    list(
        influence = influence,
        x = base_if$x,
        first_stage_influences = influences
    )
}


#' @title Fit Outcome Model
#' @description This function fits a generalized linear model for the outcome variable.
#' @param formula A formula specifying the model to be fitted.
#' @param family A family object specifying the error distribution and link function.
#' @param data A data frame containing the variables specified in the formula.
#' @param weights Optional observation weights.
#' @return A list containing fitted values, derivatives, and influence function values.
#' @export
fit_outcome_model <- function(formula, family, data, weights) {
    # Reset the formula environment to avoid scoping issues
    environment(formula) <- rlang::current_env()

    model <- stats::glm(
        formula,
        family = family,
        data = data,
        weights = weights,
        na.action = stats::na.pass,
        x = TRUE,
        y = TRUE
    )

    dlink <- family$mu.eta # derivative of mean wrt to linear predictor
    influences <- influence_glm(model)

    list(
        fitted.values = model$fitted.values,
        d_mu_d_eta = dlink(model$linear.predictor),
        influence = influences$influence,
        x = influences$x,
        y = model$y
    )
}

#' @export
fit_dr_model <- function(
    formula,
    data,
    numerator_weights,
    denominator_weights
) {
    # Reset the formula environment to avoid scoping issues
    environment(formula) <- rlang::current_env()

    model <- surrogatesR::density_ratio_glm(
        formula,
        # Make these configurable when IC is sorted out.
        family = "negative-binomial",
        link = "log",
        data = data,
        numerator_weights = numerator_weights,
        denominator_weights = denominator_weights,
        na.action = stats::na.pass,
        x = TRUE,
        y = TRUE
    )

    dlink <- model$family$density.eta # derivative of dr wrt to linear predictor
    link <- model$family$density.linkinv # desnity ratio as a funciton of eta
    influences <- influence_glm(model)

    list(
        fitted.values = link(model$linear.predictor),
        d_dr_d_eta = dlink(model$linear.predictor),
        influence = influences$influence,
        x = influences$x,
        denominator_weights = denominator_weights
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
#' @param propogate_outcomes A logical indicating whether to propogate observed outcomes from stage one into the fitted values.
#' @return A list containing fitted values, derivatives, and influence measures for the two-stage model.
#' @export
fit_outcome_model_two_stage <- function(
    surrogate_formula,
    outcome_formula,
    family,
    data,
    indicator_columns,
    surrogate_weights = NULL,
    outcome_weights = NULL,
    propogate_outcomes = FALSE
) {
    # Two stage fitting:
    # Stage 1 (Surrogate model): Model for each surrogate pattern
    # Stage 2 (Outcome model): Model for outcome using predictions from stage 1

    # Reset the formula environments to avoid scoping issues
    environment(surrogate_formula) <- rlang::current_env()
    environment(outcome_formula) <- rlang::current_env()

    if (!is.null(outcome_weights)) {
        if (sum(outcome_weights) == 0) {
            stop("All outcome weights are zero")
        }
    }
    if (!is.null(surrogate_weights)) {
        if (sum(surrogate_weights) == 0) {
            stop("All surrogate weights are zero")
        }
    }

    # First stage models using surrogates
    surrogate_models <- augment_and_regress(
        formula = surrogate_formula,
        family = family,
        data = data,
        indicator_columns = indicator_columns,
        weights = surrogate_weights
    )

    outcomes <- fitted_values(data, surrogate_models)
    if ("predicted__outcome__" %in% colnames(data)) {
        stop(
            "data already contains 'predicted__outcome__' column. Please remove it first."
        )
    }

    if (propogate_outcomes) {
        # Replace fitted values with observed outcomes where available
        y_col <- all.vars(surrogate_formula)[attr(
            terms(surrogate_formula),
            "response"
        )]
        has_outcome <- surrogate_weights > 0

        outcomes$fitted.values <- ifelse(
            has_outcome,
            data[[y_col]],
            outcomes$fitted.values
        )
        outcomes$model_number <- ifelse(has_outcome, 0, outcomes$model_number)
    }

    data$predicted__outcome__ <- outcomes$fitted.values
    outcome_formula <- stats::update.formula(
        outcome_formula,
        predicted__outcome__ ~ .
    )

    model <- stats::glm(
        outcome_formula,
        family = family,
        data = data,
        na.action = stats::na.pass,
        x = TRUE,
        weights = outcome_weights
    )

    influences <- influence_two_stage(model, surrogate_models, outcomes)

    dlink <- family$mu.eta # derivative of mean wrt to linear predictor
    list(
        fitted.values = model$fitted.values,
        d_mu_d_eta = dlink(model$linear.predictor),
        influence = influences$influence,
        first_stage_influences = influences$first_stage_influences,
        x = influences$x,
        y = outcomes # Note that this is the surrogate predicted outcome object, not the observed outcome
    )
}


potential_outcome_difference <- function(Po1, Po0) {
    treatement_effect <- Po1$mean - Po0$mean
    influence <- Po1$influence - Po0$influence
    N <- length(influence)
    est_var <- sum((influence)^2) / N^2

    out <- list()
    out$coefs <- treatement_effect
    out$std.err <- sqrt(est_var)
    out$Wald <- treatement_effect^2 / est_var
    out$PO.means <- c(Po1 = Po1$mean, Po0 = Po0$mean)
    out$PO.std.err <- c(
        Po1 = sqrt(sum(Po1$influence^2)) / N,
        Po0 = sqrt(sum(Po0$influence^2)) / N
    )

    names(out$coef) <- names(out$std.err) <- names(out$Wald) <- "ATE"
    out
}


#' @title Combine Method for Regression Adjustment
#' @description This function combines results from two outcome models to estimate treatment effects.
#' @param outcome0_model A fitted model for the control group.
#' @param outcome1_model A fitted model for the treatment group.
#' @param weights Optional observation weights.
#' @return A list containing estimated treatment effects and standard errors.
#' @export
combine_regression_adjustment <- function(
    outcome0_model,
    outcome1_model,
    weights = NULL
) {
    N <- NROW(outcome1_model$fitted.values) # N is the same for both models
    if (!is.null(weights) && any(weights < 0)) {
        stop("negative weights not allowed")
    }
    if (is.null(weights)) {
        wt <- rep(1 / N, N)
    } else {
        wt <- as.vector(weights) / sum(weights)
    }

    potential_outcomes <- function(model) {
        Po <- model$fitted.values
        Po.mean <- sum(Po * wt)
        xbar <- (model$d_mu_d_eta * wt) %*% model$x
        influence <- (Po - Po.mean) * wt * N + tcrossprod(model$influence, xbar)
        list(mean = Po.mean, influence = influence)
    }

    Po1 <- potential_outcomes(outcome1_model)
    Po0 <- potential_outcomes(outcome0_model)
    potential_outcome_difference(Po1, Po0)
}


#' @title Combine Method for Augmented Inverse Probability Weighted type estimators
#' @description This function combines results from two outcome models to estimate treatment effects.
#' @param outcome0_model A fitted model for the control group.
#' @param outcome1_model A fitted model for the treatment group.
#' @param density_ratio0_model A fitted model for the covariate density ratio of control train vs estimation.
#' @param density_ratio1_model A fitted model for the covariate density ratio of treated train vs estimation.
#' @param weights Optional observation weights.
#' @return A list containing estimated treatment effects and standard errors.
#' @export
combine_aipw <- function(
    outcome0_model,
    outcome1_model,
    density_ratio0_model,
    density_ratio1_model,
    weights = NULL
) {
    N <- NROW(outcome1_model$fitted.values) # N is the same for both models
    if (!is.null(weights) && any(weights < 0)) {
        stop("negative weights not allowed")
    }
    if (is.null(weights)) {
        wt <- rep(1 / N, N)
    } else {
        wt <- as.vector(weights) / sum(weights)
    }

    df_plt <- dplyr::tibble(
        preds = c(density_ratio0_model$fitted.values, density_ratio1_model$fitted.values),
        wt = c(density_ratio0_model$denominator_weight, density_ratio1_model$denominator_weight),
        model = c(rep("Model 0", N), rep("Model 1", N))
    ) |> dplyr::filter(wt > 0)

    plt <- df_plt |> ggplot2::ggplot(ggplot2::aes(x = preds)) +
        ggplot2::geom_histogram() +
        ggplot2::facet_wrap(~model) +
        ggplot2::labs(x = "Density Ratio Predictions", y = "Count") +
        ggplot2::theme_minimal()

    nobs = sum(wt > 0)
    study_id = ifelse(nobs == 114, "CTN 67", "CTN 51")
    save_path = paste0("oh_analyse/density_ratios-", study_id, ".pdf")
    ggplot2::ggsave(save_path, plt, width = 6, height = 4)


    potential_outcomes <- function(model, density_ratio_model) {
        Po <- model$fitted.values
        Po.mean <- sum(Po * wt)

        # Correct estimate using debiasing correction
        y_res <- model$y - model$fitted.values
        dr <- density_ratio_model$fitted.values
        wt_dr <- density_ratio_model$denominator_weight
        wt_dr <- wt_dr / sum(wt_dr)
        dr_part <- y_res * dr * wt_dr
        correction <- sum(dr_part)
        Po.mean <- Po.mean + correction

        xbar <- (model$d_mu_d_eta * (wt - wt_dr * dr)) %*% model$x
        xbar_dr <- (density_ratio_model$d_dr_d_eta * wt_dr * y_res) %*%
            density_ratio_model$x

        influence <- N *
            ((Po - Po.mean) * wt + dr_part) +
            tcrossprod(model$influence, xbar) +
            tcrossprod(density_ratio_model$influence, xbar_dr)

        list(mean = Po.mean, influence = influence)
    }

    Po1 <- potential_outcomes(outcome1_model, density_ratio1_model)
    Po0 <- potential_outcomes(outcome0_model, density_ratio0_model)
    potential_outcome_difference(Po1, Po0)
}


#' @title Combine Method for Augmented Inverse Probability Weighted type estimators using surrogates
#' @description This function combines results from two outcome models to estimate treatment effects.
#' @param outcome0_model A fitted model for the control group.
#' @param outcome1_model A fitted model for the treatment group.
#' @param density_ratio0_model A fitted model for the covariate density ratio of control train vs estimation.
#' @param density_ratio1_model A fitted model for the covariate density ratio of treated train vs estimation.
#' @param weights Optional observation weights.
#' @return A list containing estimated treatment effects and standard errors.
#' @export
combine_surrogate_aipw <- function(
    outcome0_model,
    outcome1_model,
    density_ratio0_model,
    density_ratio1_model,
    weights = NULL
) {
    N <- NROW(outcome1_model$fitted.values) # N is the same for both models
    if (!is.null(weights) && any(weights < 0)) {
        stop("negative weights not allowed")
    }
    if (is.null(weights)) {
        wt <- rep(1 / N, N)
    } else {
        wt <- as.vector(weights) / sum(weights)
    }

    potential_outcomes <- function(model, density_ratio_model) {
        Po <- model$fitted.values
        Po.mean <- sum(Po * wt)

        # Correct estimate using debiasing correction
        y_res <- model$y$fitted.values - model$fitted.values
        dr <- density_ratio_model$fitted.values
        wt_dr <- density_ratio_model$denominator_weight
        wt_dr <- wt_dr / sum(wt_dr)
        dr_part <- y_res * dr * wt_dr
        correction <- sum(dr_part)
        Po.mean <- Po.mean + correction

        xbar <- (model$d_mu_d_eta * (wt - wt_dr * dr)) %*% model$x
        xbar_dr <- (density_ratio_model$d_dr_d_eta * wt_dr * y_res) %*%
            density_ratio_model$x

        influence <- N *
            ((Po - Po.mean) * wt + dr_part) +
            tcrossprod(model$influence, xbar) +
            tcrossprod(density_ratio_model$influence, xbar_dr)

        # y here is the surrogate predicted outcome which also has model errors
        # so we must correct for these as well
        get_correction <- function(model_number) {
            first_stage_if <- model$first_stage_influences[[model_number]]
            active <- model$y$model_number == model_number
            xbar <- (model$y$d_mu_d_eta * (wt_dr * dr * active)) %*% first_stage_if$x
            tcrossprod(first_stage_if$influence, xbar)
        }
        corrections <- seq_along(model$first_stage_influences) |> lapply(get_correction)
        influence <- Reduce(`+`, corrections, influence)

        list(mean = Po.mean, influence = influence)
    }

    Po1 <- potential_outcomes(outcome1_model, density_ratio1_model)
    Po0 <- potential_outcomes(outcome0_model, density_ratio0_model)
    potential_outcome_difference(Po1, Po0)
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
#' @param surrogate.indicator.cols A named list containg two elements: "column" and "indicator".
#' These specify surrogate columns and their corresponding indicator columns in the data.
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
    surrogate.indicator.cols,
    method = "RA-outcome",
    outcome.family = "gaussian",
    treatment.effect = "ATE",
    ...
) {
    if (missing(data)) {
        stop("data must be specified")
    }
    n_obs <- nrow(data)

    if (missing(exposure.formula)) {
        stop("exposure.formula must be specified")
    }
    if (missing(outcome.formula)) {
        stop("outcome.formula must be specified")
    }

    if (missing(weights)) {
        weights <- rep(1, n_obs)
    } else if (is.numeric(weights) && any(weights < 0)) {
        stop("negative weights not allowed")
    } else if (length(weights) != n_obs) {
        stop("weights have incorrect length")
    }

    if (missing(sample.indicator)) {
        sample.indicator <- rep(TRUE, n_obs)
    } else if (length(sample.indicator) != n_obs) {
        stop("sample.indicator has incorrect length")
    }

    if (missing(outcome.indicator)) {
        outcome.indicator <- rep(TRUE, n_obs)
    } else if (length(outcome.indicator) != n_obs) {
        stop("outcome.indicator has incorrect length")
    }

    if (missing(surrogate.indicator)) {
        surrogate.indicator <- rep(TRUE, n_obs)
    } else if (length(surrogate.indicator) != n_obs) {
        stop("surrogate.indicator has incorrect length")
    }

    if (missing(surrogate.indicator.cols)) {
        surrogate.indicator.cols <- list(
            column = character(0),
            indicator = character(0)
        )
    }

    outcome.indicator <- as.logical(outcome.indicator)
    surrogate.indicator <- as.logical(surrogate.indicator)
    sample.indicator <- as.logical(sample.indicator)

    # Reset the formula environments to avoid scoping issues
    environment(exposure.formula) <- rlang::current_env()

    exposure_frame <- stats::model.frame(
        exposure.formula,
        data = data,
        drop.unused.levels = TRUE
    )
    exposure <- stats::model.response(exposure_frame, "any")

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

    ra_outcome <- function(regression_indicator) {
        # Single stage regression
        weights_y <- ifelse(regression_indicator, weights, 0)
        model0 <- fit_outcome_model(
            outcome.formula,
            family = Ofam,
            data = data,
            weights = ifelse(exposure, 0, weights_y)
        )
        model1 <- fit_outcome_model(
            outcome.formula,
            family = Ofam,
            data = data,
            weights = ifelse(exposure, weights_y, 0)
        )
        combine_regression_adjustment(
            model0,
            model1,
            weights = ifelse(sample.indicator, weights, 0)
        )
    }

    aipw_outcome <- function(regression_indicator) {
        weights_y <- ifelse(regression_indicator, weights, 0)
        sample_weights <- ifelse(sample.indicator, weights, 0)
        regression_weights0 <- ifelse(exposure, 0, weights_y)
        regression_weights1 <- ifelse(exposure, weights_y, 0)
        model0 <- fit_outcome_model(
            outcome.formula,
            family = Ofam,
            data = data,
            weights = regression_weights0
        )
        model1 <- fit_outcome_model(
            outcome.formula,
            family = Ofam,
            data = data,
            weights = regression_weights1
        )
        dr_model0 <- fit_dr_model(
            exposure.formula,
            data = data,
            numerator_weights = sample_weights,
            denominator_weights = regression_weights0
        )
        dr_model1 <- fit_dr_model(
            exposure.formula,
            data = data,
            numerator_weights = sample_weights,
            denominator_weights = regression_weights1
        )
        combine_aipw(
            model0,
            model1,
            dr_model0,
            dr_model1,
            weights = sample_weights
        )
    }

    ra_surrogate <- function(first_stage_indicator, second_stage_indicator) {
        # Two stage regression
        weights_t <- ifelse(first_stage_indicator, weights, 0)
        regression_weights0 <- ifelse(!exposure & second_stage_indicator, weights, 0)
        regression_weights1 <- ifelse(exposure & second_stage_indicator, weights, 0)
        model0 <- fit_outcome_model_two_stage(
            surrogate.formula,
            outcome.formula,
            family = Ofam,
            data = data,
            indicator_columns = surrogate.indicator.cols,
            surrogate_weights = ifelse(exposure, 0, weights_t),
            outcome_weights = regression_weights0
        )
        model1 <- fit_outcome_model_two_stage(
            surrogate.formula,
            outcome.formula,
            family = Ofam,
            data = data,
            indicator_columns = surrogate.indicator.cols,
            surrogate_weights = ifelse(exposure, weights_t, 0),
            outcome_weights = regression_weights1
        )
        combine_regression_adjustment(
            model0,
            model1,
            weights = ifelse(sample.indicator, weights, 0)
        )
    }

    aipw_partial_surrogate <- function(first_stage_indicator, second_stage_indicator) {
        # Two stage regression
        # Correct using density ratio from second stage regression
        weights_t <- ifelse(first_stage_indicator, weights, 0)
        sample_weights <- ifelse(sample.indicator, weights, 0)
        first_stage_weights0 <- ifelse(exposure & first_stage_indicator, 0, weights_t)
        first_stage_weights1 <- ifelse(exposure & first_stage_indicator, weights_t, 0)
        second_stage_weights0 <- ifelse(!exposure & second_stage_indicator, weights, 0)
        second_stage_weights1 <- ifelse(exposure & second_stage_indicator, weights, 0)
        model0 <- fit_outcome_model_two_stage(
            surrogate.formula,
            outcome.formula,
            family = Ofam,
            data = data,
            indicator_columns = surrogate.indicator.cols,
            surrogate_weights = first_stage_weights0,
            outcome_weights = second_stage_weights0
        )
        model1 <- fit_outcome_model_two_stage(
            surrogate.formula,
            outcome.formula,
            family = Ofam,
            data = data,
            indicator_columns = surrogate.indicator.cols,
            surrogate_weights = first_stage_weights1,
            outcome_weights = second_stage_weights1
        )
        dr_model0 <- fit_dr_model(
            exposure.formula,
            data = data,
            numerator_weights = sample_weights,
            denominator_weights = second_stage_weights0
        )
        dr_model1 <- fit_dr_model(
            exposure.formula,
            data = data,
            numerator_weights = sample_weights,
            denominator_weights = second_stage_weights1
        )
        combine_surrogate_aipw(
            model0,
            model1,
            dr_model0,
            dr_model1,
            weights = sample_weights
        )
    }

    if (method == "RA-surrogate-pooled") {
        output <- ra_surrogate(
            first_stage_indicator = outcome.indicator, # & surrogate.indicator,
            second_stage_indicator = surrogate.indicator
        )
    } else if (method == "RA-surrogate-unpooled") {
        output <- ra_surrogate(
            first_stage_indicator = outcome.indicator, # & surrogate.indicator,
            second_stage_indicator = sample.indicator & surrogate.indicator
        )
    } else if (method == "AIPW-surrogate-pooled") {
        output <- aipw_partial_surrogate(
            first_stage_indicator = outcome.indicator, # & surrogate.indicator,
            second_stage_indicator = surrogate.indicator
        )
    } else if (method == "AIPW-surrogate-unpooled") {
        output <- aipw_partial_surrogate(
            first_stage_indicator = outcome.indicator, # & surrogate.indicator,
            second_stage_indicator = sample.indicator & surrogate.indicator
        )
    } else if (method == "RA-outcome") {
        output <- ra_outcome(outcome.indicator)
    } else if (method == "AIPW-outcome") {
        output <- aipw_outcome(outcome.indicator)
    } else {
        stop("Method not recognized")
    }

    output$Method <- method
    output$call <- match.call(expand.dots = FALSE)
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

# With coefs influence
#    study                        method    estimate  std.error      ci_low    ci_high
# 1 CTN 67        Surrogate with pooling  0.10243596 0.10331762 -0.10006285 0.30493478
# 2 CTN 51        Surrogate with pooling -0.01216329 0.01886354 -0.04913516 0.02480857
# 3 CTN 67    Surrogates without pooling  0.09903939 0.10629857 -0.10930197 0.30738076
# 4 CTN 51    Surrogates without pooling -0.01391263 0.01887366 -0.05090431 0.02307906
# 5 CTN 67 No surrogates (double-robust)  0.10009123 0.08574499 -0.06796587 0.26814832
# 6 CTN 51 No surrogates (double-robust) -0.01362212 0.01861201 -0.05010098 0.02285675
# 7 CTN 67                 No surrogates  0.10009123 0.08574499 -0.06796587 0.26814832
# 8 CTN 51                 No surrogates -0.01488134 0.01891560 -0.05195523 0.02219255

# Without coefs influence
#    study                        method    estimate   std.error      ci_low       ci_high
# 1 CTN 67        Surrogate with pooling  0.10243596 0.011923546  0.07906624  0.1258056847
# 2 CTN 51        Surrogate with pooling -0.01216329 0.005944072 -0.02381346 -0.0005131274
# 3 CTN 67    Surrogates without pooling  0.09903939 0.016380766  0.06693368  0.1311451065
# 4 CTN 51    Surrogates without pooling -0.01391263 0.006102802 -0.02587390 -0.0019513546
# 5 CTN 67 No surrogates (double-robust)  0.10009123 0.011729920  0.07710101  0.1230814464
# 6 CTN 51 No surrogates (double-robust) -0.01362212 0.018039726 -0.04897933  0.0217350951
# 7 CTN 67                 No surrogates  0.10009123 0.011729920  0.07710101  0.1230814464
# 8 CTN 51                 No surrogates -0.01488134 0.006121941 -0.02688012 -0.0028825550
