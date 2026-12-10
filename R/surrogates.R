#' @title Potential Outcome Difference
#' @description Computes the ATE as a difference in potential outcome means,
#' with influence-function-based standard errors.
#' @param Po1 A list with elements \code{mean} and \code{influence} for the treated potential outcome.
#' @param Po0 A list with elements \code{mean} and \code{influence} for the control potential outcome.
#' @return A list containing the ATE estimate, standard error, Wald statistic, and potential outcome summaries.
#' @export
potential_outcome_difference <- function(Po1, Po0) {
    treatment_effect <- Po1$mean - Po0$mean
    influence <- Po1$influence - Po0$influence
    N <- length(influence)
    est_var <- sum((influence)^2) / N^2

    out <- list()
    out$coefs <- treatment_effect
    out$std.err <- sqrt(est_var)
    out$Wald <- treatment_effect^2 / est_var
    out$PO.means <- c(Po1 = Po1$mean, Po0 = Po0$mean)
    out$PO.std.err <- c(
        Po1 = sqrt(sum(Po1$influence^2)) / N,
        Po0 = sqrt(sum(Po0$influence^2)) / N
    )
    out$influence <- influence

    names(out$coefs) <- names(out$std.err) <- names(out$Wald) <- "ATE"
    out
}


#' @title Potential Outcome Mean via Regression Adjustment
#' @description Computes the potential outcome mean and influence function for one treatment arm
#' using regression adjustment (g-computation).
#' @param model A fitted outcome model from \code{fit_model} or \code{fit_model_two_stage}.
#' @param weights A vector of weights identifying the target population.
#' @param use_delta_method A logical value indicating whether to use the delta method for variance estimation.
#' @return A list with elements \code{mean} and \code{influence}.
#' @export
potential_outcome_ra <- function(model, weights, use_delta_method = TRUE) {
    om <- model$outcome
    N <- NROW(om$fitted.values)
    wt <- as.vector(weights) / sum(weights)

    Po <- om$fitted.values
    Po.mean <- sum(Po * wt)
    influence <- (Po - Po.mean) * wt * N

    if (!use_delta_method) {
        return(list(mean = Po.mean, influence = influence))
    }

    # Use delta method to correct for coefficient estimation error
    xbar <- (om$d_mu_d_eta * wt) %*% om$x
    influence <- influence + tcrossprod(om$influence, xbar)

    list(mean = Po.mean, influence = influence)
}


#' @title Potential Outcome Mean via AIPW (single-stage)
#' @description Computes the potential outcome mean and influence function for one treatment arm
#' using augmented inverse probability weighting with a single-stage outcome model.
#' The density ratio model is read from \code{outcome_model$dr}.
#' @param model A fitted model from \code{fit_model} with \code{dr_formula} specified.
#' @param weights A vector of weights identifying the target population.
#' @param use_delta_method A logical value indicating whether to use the delta method for variance estimation.
#' @return A list with elements \code{mean} and \code{influence}.
#' @export
potential_outcome_aipw <- function(model, weights, use_delta_method = TRUE) {
    om <- model$outcome
    density_ratio_model <- model$dr
    if (is.null(density_ratio_model)) {
        stop("model$dr is NULL. Fit the model with dr_formula to use AIPW.")
    }

    N <- NROW(om$fitted.values)
    wt <- as.vector(weights) / sum(weights)

    Po <- om$fitted.values
    Po.mean <- sum(Po * wt)

    # Residuals (NA outcomes get zero residual; DR weights are zero there anyway)
    y_res <- ifelse(is.na(om$residual), 0, om$residual)

    # Density ratio correction
    dr <- density_ratio_model$fitted.values
    wt_dr <- density_ratio_model$normalized_denominator_weights
    dr_correction <- y_res * dr * wt_dr
    Po.mean <- Po.mean + sum(dr_correction)

    # Influence function
    influence <- N * ((Po - Po.mean) * wt + dr_correction)
    if (!use_delta_method) {
        return(list(mean = Po.mean, influence = influence))
    }

    # Use delta method to correct for coefficient estimation error
    # outcome model correction
    xbar <- (om$d_mu_d_eta * (wt - wt_dr * dr)) %*% om$x
    influence <- influence + tcrossprod(om$influence, xbar)

    # density ratio model correction
    xbar_dr <- (density_ratio_model$d_dr_d_eta * wt_dr * y_res) %*%
        density_ratio_model$x
    influence <- influence + tcrossprod(density_ratio_model$influence, xbar_dr)

    list(mean = Po.mean, influence = influence)
}


#' @title Potential Outcome Mean via AIPW (two-stage, surrogate-based)
#' @description Computes the potential outcome mean and influence function for one treatment arm
#' using augmented inverse probability weighting with a two-stage surrogate outcome model.
#' The density ratio model is read from \code{outcome_model$outcome_dr}.
#' @param model A fitted two-stage outcome model from \code{fit_model_two_stage} with DR.
#' @param weights A vector of weights identifying the target population.
#' @param use_delta_method A logical value indicating whether to use the delta method for variance estimation.
#' @return A list with elements \code{mean} and \code{influence}.
#' @export
potential_outcome_surrogate_aipw <- function(
    model,
    weights,
    use_delta_method = TRUE
) {
    om <- model$outcome
    density_ratio_model <- model$dr
    surr_models <- model$surrogate_models

    if (is.null(density_ratio_model)) {
        stop("model$dr is NULL. Use compute_dr=TRUE when fitting.")
    }

    N <- NROW(om$fitted.values)
    wt <- as.vector(weights) / sum(weights)

    Po <- om$fitted.values
    Po.mean <- sum(Po * wt)

    # Density ratio correction (second stage)
    surr_res <- om$residual
    dr2 <- density_ratio_model$fitted.values
    wt_dr2 <- density_ratio_model$normalized_denominator_weights
    dr_correction_2 <- surr_res * dr2 * wt_dr2
    Po.mean <- Po.mean + sum(dr_correction_2)

    # Per-pattern quantities used in both the point estimator and delta method.
    # Patterns with a degenerate per-pattern DR (dr is NULL) contribute zero
    # to the first-stage correction; their dr1 and wt_dr1 are set to zero.
    model_numbers <- seq_along(surr_models)
    pattern_info <- lapply(model_numbers, function(r) {
        surr_model <- surr_models[[r]]
        active <- om$surrogate_outcomes$model_number == r
        if (is.null(surr_model$dr)) {
            dr1 <- rep(0, N)
            wt_dr1 <- rep(0, N)
        } else {
            dr1 <- surr_model$dr$fitted.values
            wt_dr1 <- surr_model$dr$normalized_denominator_weights
        }
        list(
            active = active,
            # P(R=r | second_stage_sample)
            model_wt = weighted.mean(active, wt_dr2),
            y_res = surr_model$outcome$residual,
            dr1 = dr1,
            wt_dr1 = wt_dr1,
            surr_model = surr_model
        )
    })

    # Factorized first-stage correction:
    #   dr_correction_1 = dr2 * inner_sum
    # where inner_sum_i = sum_r p_r * wt_dr1_{r,i} * dr1_{r,i} * y_res_{r,i}.
    inner_sum <- Reduce(
        `+`,
        lapply(pattern_info, function(pi) {
            pi$model_wt * pi$wt_dr1 * pi$dr1 * pi$y_res
        })
    )
    dr_correction_1 <- dr2 * inner_sum
    Po.mean <- Po.mean + sum(dr_correction_1)

    # Influence function (sampling variability terms only). Po.mean includes
    # both corrections, so these influence values sum to zero.
    influence <- N * ((Po - Po.mean) * wt + dr_correction_2 + dr_correction_1)
    if (!use_delta_method) {
        return(list(mean = Po.mean, influence = influence))
    }

    # --- Delta-method corrections ---
    # For each nuisance hat(nu) with parameter theta_nu, we add
    #   tcrossprod(IF_nu, xbar_nu)
    # where xbar_nu = sum_i (d Psi / d hat(nu)_i) * d_nu_d_eta_i * x_i^{(nu)}.

    # (i) Second-stage outcome regression mu:
    # coefficient w in term 1, -wt_dr2*dr2 in term 2.
    xbar_mu <- (om$d_mu_d_eta * (wt - wt_dr2 * dr2)) %*% om$x
    influence <- influence + tcrossprod(om$influence, xbar_mu)

    # (ii) Second-stage density ratio dr2:
    # coef in term 2 is wt_dr2*surr_res; coef in first-stage correction is
    # inner_sum (factored above), so total coef is their sum.
    coef_dr2 <- wt_dr2 * surr_res + inner_sum
    xbar_dr2 <- (density_ratio_model$d_dr_d_eta * coef_dr2) %*%
        density_ratio_model$x
    influence <- influence + tcrossprod(density_ratio_model$influence, xbar_dr2)

    # (iii) Per-pattern first-stage outcome regressions m_r:
    # coef of m_{r,i} = wt_dr2*dr2*I{r_i=r}  -  p_r*wt_dr1_{r,i}*dr2*dr1_{r,i}
    for (r in model_numbers) {
        pi <- pattern_info[[r]]
        om_r <- pi$surr_model$outcome
        coef_m_r <- wt_dr2 *
            dr2 *
            pi$active -
            pi$model_wt * pi$wt_dr1 * dr2 * pi$dr1
        xbar_m_r <- (om_r$d_mu_d_eta * coef_m_r) %*% om_r$x
        influence <- influence + tcrossprod(om_r$influence, xbar_m_r)
    }

    # (iv) Per-pattern first-stage density ratios dr1_r:
    # coef of dr1_{r,i} = p_r * wt_dr1_{r,i} * dr2 * y_res_{r,i}
    for (r in model_numbers) {
        pi <- pattern_info[[r]]
        dr1_model <- pi$surr_model$dr
        if (is.null(dr1_model)) {
            next
        }
        coef_dr1_r <- pi$model_wt * pi$wt_dr1 * dr2 * pi$y_res
        xbar_dr1_r <- (dr1_model$d_dr_d_eta * coef_dr1_r) %*% dr1_model$x
        influence <- influence + tcrossprod(dr1_model$influence, xbar_dr1_r)
    }

    list(mean = Po.mean, influence = influence)
}


# outcome.model is a model for Y~X
# surrogate.model is an optional first stage model for Y~T+X
#'
#' @title Treatment Effect Estimation with Surrogate Variables
#'
#' @description This function estimates treatment effects using optional surrogate variables.
#' It supports various methods including pooled and unpooled surrogate models, as well as outcome regression.
#'
#' @param exposure.formula A formula whose left-hand side is the (binary) exposure variable.
#' For the AIPW methods, its right-hand side gives the covariates of the second-stage
#' density ratio model (the covariate density ratio between the target sample and the
#' regression sample).
#' @param outcome.formula A formula for the outcome variable.
#' @param surrogate.formula A formula for the surrogate variable (optional).
#' @param surrogate.dr.formula Optional formula giving the covariates of the first-stage
#' density ratio models used by the "AIPW-surrogate-*" methods; any left-hand side is ignored.
#' For each surrogate pattern, the first-stage density ratio compares the joint distribution
#' of the observed surrogates and covariates between the second-stage sample with that
#' pattern and the first-stage regression sample, so it must include the surrogate columns.
#' If \code{NULL} (default), the union of the right-hand-side terms of
#' \code{exposure.formula} and \code{surrogate.formula} is used. Surrogates that are
#' unobserved for a pattern are zeroed by the augmentation step and drop out of that
#' pattern's fit automatically.
#' @param data A data frame containing the variables specified in the formulas. The column
#' names \code{weights___}, \code{augmented_outcome___}, \code{augmented_weights___},
#' \code{dr_outcome___}, \code{predicted__outcome__}, \code{idx} and \code{model_number}
#' are reserved for internal use and must not be present.
#' @param weights Optional weights for the observations.
#' @param sample.indicator A logical vector indicating which observations are in the estimation sample.
#' These are required to have surrogates when surrogate variables are used.
#' @param outcome.indicator A logical vector indicating observations for which the outcome is observed.
#' @param surrogate.indicator A logical vector indicating observations for which the surrogate is observed (optional).
#' @param surrogate.indicator.cols A named list containing two elements: "column" and "indicator".
#' These specify surrogate columns and their corresponding indicator columns in the data.
#' @param method The method to use for estimation: one of "RA-outcome", "AIPW-outcome",
#' "RA-surrogate-pooled", "RA-surrogate-unpooled", "AIPW-surrogate-pooled" or
#' "AIPW-surrogate-unpooled".
#' @param outcome.family The family of the outcome variable, default is "gaussian".
#' @param treatment.effect The type of treatment effect to estimate, default is "ATE".
#' @param use_delta_method Logical. If TRUE (default), influence functions include delta method
#' corrections for regression coefficient estimation error. If FALSE, only the sampling
#' variability of the plug-in estimator is accounted for, which may underestimate variance.
#' @param model_method Character string: \code{"glm"} (default) or \code{"ranger"}.
#' @param ... Additional arguments passed to the underlying functions.
#' @return An object of class "teffect" containing the estimated treatment effects and other relevant information.
#' For the "AIPW-surrogate-*" methods, the element \code{surrogate.dr.formula} records the
#' first-stage density ratio formula that was used.
#' @export
teffects <- function(
    exposure.formula,
    outcome.formula,
    surrogate.formula,
    surrogate.dr.formula = NULL,
    data,
    weights,
    sample.indicator,
    outcome.indicator,
    surrogate.indicator,
    surrogate.indicator.cols,
    method = "RA-outcome",
    outcome.family = "gaussian",
    treatment.effect = "ATE",
    use_delta_method = TRUE,
    model_method = "glm",
    ...
) {
    model_method <- match.arg(model_method, c("glm", "ranger"))
    if (model_method == "ranger" && use_delta_method) {
        warning(
            "Delta method is not supported with ranger. Setting use_delta_method=FALSE."
        )
        use_delta_method <- FALSE
    }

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

    if (missing(weights) || is.null(weights)) {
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

    # First-stage density ratio covariates. In the EIF the first-stage ratio
    # beta_r is a joint density ratio over the observed surrogates T^r and the
    # covariates W, so by default it uses the union of the exposure.formula and
    # surrogate.formula terms. Surrogates unobserved for a pattern are zeroed
    # by augment_and_regress() and alias out of that pattern's fit.
    if (is.null(surrogate.dr.formula) && !missing(surrogate.formula)) {
        dr_terms <- union(
            attr(stats::terms(exposure.formula), "term.labels"),
            attr(stats::terms(surrogate.formula), "term.labels")
        )
        surrogate.dr.formula <- if (length(dr_terms) == 0) {
            ~1
        } else {
            stats::reformulate(dr_terms)
        }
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
    Ofam <- outcome.family
    if (is.function(Ofam)) {
        Ofam <- Ofam()
    }
    ofam <- Ofam$family
    if (is.null(ofam)) {
        print(Ofam)
        stop("'family' not recognized")
    }

    sample_weights <- ifelse(sample.indicator, weights, 0)

    # Fit outcome model for one treatment arm
    fit_arm_outcome <- function(
        regression_indicator,
        treated,
        compute_dr = FALSE
    ) {
        weights_y <- ifelse(regression_indicator, weights, 0)
        arm_weights <- ifelse(exposure == treated, weights_y, 0)
        fit_model(
            outcome.formula,
            family = Ofam,
            data = data,
            weights = arm_weights,
            dr_formula = if (compute_dr) exposure.formula,
            dr_numerator_weights = if (compute_dr) sample_weights,
            model_method = model_method,
            ...
        )
    }

    # Fit two-stage surrogate model for one treatment arm
    fit_arm_surrogate <- function(
        first_stage_indicator,
        second_stage_indicator,
        treated,
        compute_dr = FALSE
    ) {
        weights_t <- ifelse(first_stage_indicator, weights, 0)
        surr_weights <- ifelse(exposure == treated, weights_t, 0)
        out_weights <- ifelse(
            (exposure == treated) & second_stage_indicator,
            weights,
            0
        )
        fit_model_two_stage(
            surrogate.formula,
            outcome.formula,
            family = Ofam,
            data = data,
            indicator_columns = surrogate.indicator.cols,
            surrogate_weights = surr_weights,
            outcome_weights = out_weights,
            surrogate_dr_formula = if (compute_dr) surrogate.dr.formula,
            outcome_dr_formula = if (compute_dr) exposure.formula,
            dr_numerator_weights = if (compute_dr) sample_weights,
            model_method = model_method,
            ...
        )
    }

    if (method == "RA-outcome") {
        model1 <- fit_arm_outcome(outcome.indicator, TRUE)
        model0 <- fit_arm_outcome(outcome.indicator, FALSE)
        Po1 <- potential_outcome_ra(model1, sample_weights, use_delta_method)
        Po0 <- potential_outcome_ra(model0, sample_weights, use_delta_method)
    } else if (method == "AIPW-outcome") {
        model1 <- fit_arm_outcome(outcome.indicator, TRUE, compute_dr = TRUE)
        model0 <- fit_arm_outcome(outcome.indicator, FALSE, compute_dr = TRUE)
        Po1 <- potential_outcome_aipw(model1, sample_weights, use_delta_method)
        Po0 <- potential_outcome_aipw(model0, sample_weights, use_delta_method)
    } else if (method == "RA-surrogate-pooled") {
        model1 <- fit_arm_surrogate(
            outcome.indicator,
            surrogate.indicator,
            TRUE
        )
        model0 <- fit_arm_surrogate(
            outcome.indicator,
            surrogate.indicator,
            FALSE
        )
        Po1 <- potential_outcome_ra(model1, sample_weights, use_delta_method)
        Po0 <- potential_outcome_ra(model0, sample_weights, use_delta_method)
    } else if (method == "RA-surrogate-unpooled") {
        ss <- sample.indicator & surrogate.indicator
        model1 <- fit_arm_surrogate(outcome.indicator, ss, TRUE)
        model0 <- fit_arm_surrogate(outcome.indicator, ss, FALSE)
        Po1 <- potential_outcome_ra(model1, sample_weights, use_delta_method)
        Po0 <- potential_outcome_ra(model0, sample_weights, use_delta_method)
    } else if (method == "AIPW-surrogate-pooled") {
        model1 <- fit_arm_surrogate(
            outcome.indicator,
            surrogate.indicator,
            TRUE,
            compute_dr = TRUE
        )
        model0 <- fit_arm_surrogate(
            outcome.indicator,
            surrogate.indicator,
            FALSE,
            compute_dr = TRUE
        )
        Po1 <- potential_outcome_surrogate_aipw(
            model1,
            sample_weights,
            use_delta_method
        )
        Po0 <- potential_outcome_surrogate_aipw(
            model0,
            sample_weights,
            use_delta_method
        )
    } else if (method == "AIPW-surrogate-unpooled") {
        ss <- sample.indicator & surrogate.indicator
        model1 <- fit_arm_surrogate(
            outcome.indicator,
            ss,
            TRUE,
            compute_dr = TRUE
        )
        model0 <- fit_arm_surrogate(
            outcome.indicator,
            ss,
            FALSE,
            compute_dr = TRUE
        )
        Po1 <- potential_outcome_surrogate_aipw(
            model1,
            sample_weights,
            use_delta_method
        )
        Po0 <- potential_outcome_surrogate_aipw(
            model0,
            sample_weights,
            use_delta_method
        )
    } else {
        stop("Method not recognized")
    }

    output <- potential_outcome_difference(Po1, Po0)
    output$model1 <- model1
    output$model0 <- model0
    output$Method <- method
    if (method %in% c("AIPW-surrogate-pooled", "AIPW-surrogate-unpooled")) {
        output$surrogate.dr.formula <- surrogate.dr.formula
    }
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
