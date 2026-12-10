#' @title Fit Model (Dispatcher)
#' @description Dispatches to the appropriate model fitting function based on \code{model_method}.
#' @param formula A formula for the outcome model.
#' @param family A family object for the GLM (ignored by some methods).
#' @param data A data frame.
#' @param weights Observation weights.
#' @param dr_formula Optional formula for the density ratio model.
#' @param dr_numerator_weights Optional numerator weights for the density ratio.
#' @param model_method Character string: \code{"glm"} (default) or \code{"ranger"}.
#' @param ... Additional arguments passed to the fitting method (passed to
#'   \code{ranger::ranger} when \code{model_method = "ranger"}, ignored when
#'   \code{model_method = "glm"}).
#' @return A list containing outcome model results and optionally density ratio results.
#' @export
fit_model <- function(
    formula,
    family,
    data,
    weights,
    dr_formula = NULL,
    dr_numerator_weights = NULL,
    model_method = "glm",
    ...
) {
    switch(
        model_method,
        glm = fit_glm(
            formula,
            family,
            data,
            weights,
            dr_formula,
            dr_numerator_weights,
            ...
        ),
        ranger = fit_ranger(
            formula,
            family,
            data,
            weights,
            dr_formula,
            dr_numerator_weights,
            ...
        ),
        stop("Unknown model_method: ", model_method)
    )
}

#' @title Fit Two-Stage Model (Dispatcher)
#' @description Dispatches to the appropriate two-stage model fitting function based on \code{model_method}.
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
#' @param model_method Character string: \code{"glm"} (default) or \code{"ranger"}.
#' @param ... Additional arguments passed to the fitting method (passed to
#'   \code{ranger::ranger} when \code{model_method = "ranger"}, ignored when
#'   \code{model_method = "glm"}).
#' @return A list containing outcome model results and optionally density ratio results.
#' @export
fit_model_two_stage <- function(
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
    model_method = "glm",
    ...
) {
    switch(
        model_method,
        glm = fit_glm_two_stage(
            surrogate_formula,
            outcome_formula,
            family,
            data,
            indicator_columns,
            surrogate_weights,
            outcome_weights,
            propagate_outcomes,
            surrogate_dr_formula,
            outcome_dr_formula,
            dr_numerator_weights,
            ...
        ),
        ranger = fit_ranger_two_stage(
            surrogate_formula,
            outcome_formula,
            family,
            data,
            indicator_columns,
            surrogate_weights,
            outcome_weights,
            propagate_outcomes,
            surrogate_dr_formula,
            outcome_dr_formula,
            dr_numerator_weights,
            ...
        ),
        stop("Unknown model_method: ", model_method)
    )
}


#' @title Augment and Regress
#' @description This function augments the data with indicator columns and fits a regression model for each pattern of indicators.
#' @param formula A formula specifying the model to be fitted.
#' @param family A family object specifying the error distribution and link function to be used in the model.
#' @param data A data frame containing the variables specified in the formula.
#' @param indicator_columns A data frame containing columns and their corresponding indicator names.
#' @param weights Optional observation weights.
#' @param dr_formula Optional formula for the density ratio model.
#' @param dr_numerator_weights Optional numerator weights for the density ratio.
#' @param model_method Character string: \code{"glm"} (default) or \code{"ranger"}.
#' @param ... Additional arguments passed to the fitting method (passed to
#'   \code{ranger::ranger} when \code{model_method = "ranger"}, ignored when
#'   \code{model_method = "glm"}).
#' @return A list containing the fitted models and the patterns of indicators.
#' @export
augment_and_regress <- function(
    formula,
    family,
    data,
    indicator_columns,
    weights = NULL,
    dr_formula = NULL,
    dr_numerator_weights = NULL,
    model_method = "glm",
    ...
) {
    environment(formula) <- rlang::current_env()
    n_obs <- nrow(data)

    if (is.null(weights)) {
        weights <- rep(1, n_obs)
    }

    # Fit models only for masking patterns observed in the data.
    masking_patterns <- data |>
        dplyr::select(dplyr::all_of(unname(indicator_columns$indicator))) |>
        dplyr::distinct() |>
        data.frame()

    results <- list(
        models = vector("list", nrow(masking_patterns)),
        patterns = masking_patterns
    )

    for (i in seq_len(nrow(masking_patterns))) {
        data_aug <- data
        pattern_weights <- rep(1, n_obs)
        active <- rep(TRUE, n_obs)

        # For each surrogate column, either:
        # - require it to be observed (pattern=1): zero out weights where missing
        # - treat it as missing (pattern=0): zero out the column values
        # Also track exact pattern match via 'active'
        for (j in seq_len(ncol(masking_patterns))) {
            col_name <- indicator_columns$column[[j]]
            ind_name <- indicator_columns$indicator[[j]]
            matches <- data_aug[[ind_name]] == masking_patterns[i, j]
            active <- active & matches

            if (masking_patterns[i, j] == 1) {
                # This surrogate must be observed for this pattern
                pattern_weights <- ifelse(matches, pattern_weights, 0)
            }

            if (masking_patterns[i, j] == 0) {
                # This surrogate is missing for this pattern; zero out values
                data_aug[[col_name]] <- 0
                data_aug[[ind_name]] <- 0
            }
        }

        regression_weights <- ifelse(pattern_weights == 1, weights, 0)
        if (all(regression_weights == 0)) {
            results$models[[i]] <- NULL
            next
        }

        # DR numerator weights restricted to this exact pattern. If the per-
        # pattern DR numerator is all zero, the DR fit is degenerate
        # (sum(num) = 0 produces NaN augmented weights). Skip the DR fit but
        # keep the first-stage outcome model so downstream joins still work.
        pattern_dr_formula <- dr_formula
        pattern_dr_numerator <- NULL
        if (!is.null(dr_numerator_weights)) {
            pattern_dr_numerator <- dr_numerator_weights * active
            if (all(pattern_dr_numerator == 0)) {
                pattern_dr_formula <- NULL
                pattern_dr_numerator <- NULL
            }
        }

        results$models[[i]] <- fit_model(
            formula,
            family = family,
            data = data_aug,
            weights = regression_weights,
            dr_formula = pattern_dr_formula,
            dr_numerator_weights = pattern_dr_numerator,
            model_method = model_method,
            ...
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
#' @return A data frame with fitted values, model indices, and optionally DR fields.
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

    # has_dr is TRUE if any model has a DR (some patterns may be degenerate
    # and have dr = NULL; those get NA-filled DR columns).
    has_dr <- any(sapply(results$models, function(m) !is.null(m$dr)))

    get_fits <- function(model_number) {
        m <- results$models[[model_number]]
        om <- m$outcome
        n <- length(om$fitted.values)
        out <- dplyr::tibble(
            row.names = NULL,
            idx = seq_len(n),
            model_number = model_number,
            fitted.values = om$fitted.values,
            d_mu_d_eta = om$d_mu_d_eta,
        )
        if (has_dr) {
            dr <- m$dr
            if (is.null(dr)) {
                out$dr.fitted.values <- NA_real_
                out$dr.d_dr_d_eta <- NA_real_
                out$dr.denominator_weights <- NA_real_
                out$dr.normalized_denominator_weights <- NA_real_
            } else {
                out$dr.fitted.values <- dr$fitted.values
                out$dr.d_dr_d_eta <- dr$d_dr_d_eta
                out$dr.denominator_weights <- dr$denominator_weights
                out$dr.normalized_denominator_weights <- dr$normalized_denominator_weights
            }
        }
        out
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
