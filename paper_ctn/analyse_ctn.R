#!/usr/bin/env Rscript
#
# CTN analysis: study-specific ATEs (naltrexone vs. buprenorphine / TAU) in
# CTN 51 and CTN 67, estimated with and without surrogates using GLM and
# ranger backends. One script, configured by command-line options, covering
# the settings that were previously spread over paper_ctn_old/*.R.
#
# Usage (from the repository root or from paper_ctn/):
#
#   Rscript paper_ctn/analyse_ctn.R --problem=comp_score_1surr
#   Rscript paper_ctn/analyse_ctn.R --problem=comp_score_several_surr --analyses=glm_delta,ranger
#   Rscript paper_ctn/analyse_ctn.R --problem=relapse24_surr_relapse12 --analyses=glm_delta,glm_bootstrap --n_boot=200
#   Rscript paper_ctn/analyse_ctn.R --problem=custom --outcome=composite_score --surrogates=initiation_relapse_wk24,pain_24
#   Rscript paper_ctn/analyse_ctn.R --help
#
# Presets (--problem):
#   comp_score_1surr          composite_score; surrogate initiation_relapse_wk24
#   comp_score_several_surr   composite_score; initiation_relapse_wk24 + week-24 EQ-5D items
#   relapse24_surr_relapse12  wk24.relapse_this_week; surrogate wk12.relapse_this_week;
#                             outcome treated as observed in CTN 51 only
#   custom                    set --outcome, --surrogates and --outcome_observed_in yourself
#
# Any preset value can be overridden by the corresponding option.
#
# Options (defaults in brackets):
#   --analyses=...            comma list of glm_delta, glm_no_delta, glm_bootstrap, ranger
#                             [glm_delta,glm_no_delta,ranger]
#   --methods=...             comma list of teffects methods [all six]
#   --studies=...             target studies [67,51]
#   --outcome=NAME            outcome column
#   --surrogates=a,b,c        surrogate columns
#   --outcome_observed_in=... study ids in which the outcome counts as observed, or "all";
#                             rows with a missing outcome are never counted as observed
#   --family=NAME             outcome GLM family [quasibinomial]
#   --exposure_covariates=... covariates of the exposure formula, i.e. of the second-stage
#                             density ratio [sex,age,xrace,edu,mar]; "all" for every covariate
#   --surrogate_dr=MODE       first-stage density ratio covariates for AIPW-surrogate methods:
#                             exposure_plus_surrogates [default], exposure, or package
#                             (package = surrogatesR default, union of exposure and surrogate terms)
#   --surrogate_dr_covariates=a,b,c
#                             explicit covariate list for the first-stage density ratio
#                             (overrides --surrogate_dr); useful to keep only a subset of the
#                             surrogates when per-pattern samples are small
#   --require_surrogate       restrict the second-stage sample to rows with any surrogate observed
#   --baseline_missing_indicator=T/F
#                             include the indicator for a missing baseline composite score among
#                             the outcome-model covariates [FALSE]. Its per-arm coefficients are
#                             estimated from 3 and 5 CTN 51 participants and applied to every
#                             CTN 67 participant, which drove the CTN 67 composite-score estimates
#                             in the original analysis; the baseline score itself stays in the
#                             models, median-filled where missing
#   --min_pattern_n=N         coarsen rare surrogate missingness patterns [0 = off]: a participant
#                             whose pattern occurs fewer than N times is treated as if the
#                             surrogates distinguishing it from the most informative common
#                             pattern nested within it were unobserved (e.g. an unreturned
#                             questionnaire); rare patterns give degenerate per-pattern density
#                             ratios
#   --num_trees=N             ranger trees [500]
#   --equal_case_weights=T/F  ranger density-ratio fits with equal case weights [TRUE]
#   --n_boot=N                Bayesian bootstrap replicates [500]
#   --seed=N                  random seed [42]
#   --tag=TEXT                suffix for output file names
#   --out_dir=DIR             output directory [paper_ctn/results]
#   --data=PATH               .rds file to analyse instead of the harmonized CTN file; it must
#                             hold the same columns (derived columns may be added)
#   --help                    print this header and exit

suppressPackageStartupMessages({
    library(dplyr)
    library(tibble)
    library(surrogatesR)
})

# ---------------------------------------------------------------------------
# Command-line options
# ---------------------------------------------------------------------------

parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {
    opts <- list()
    for (a in args) {
        if (!startsWith(a, "--")) {
            stop(
                "Unrecognised argument: ",
                a,
                ". Options take the form --key=value."
            )
        }
        kv <- sub("^--", "", a)
        if (grepl("=", kv, fixed = TRUE)) {
            key <- sub("=.*$", "", kv)
            val <- sub("^[^=]*=", "", kv)
        } else {
            key <- kv
            val <- "TRUE"
        }
        opts[[gsub("-", "_", key)]] <- val
    }
    opts
}

split_csv <- function(x) {
    if (is.null(x) || !nzchar(x)) {
        return(character(0))
    }
    trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

as_flag <- function(x, default) {
    if (is.null(x)) {
        return(default)
    }
    toupper(x) %in% c("TRUE", "T", "1", "YES")
}

script_path <- function() {
    file_arg <- grep(
        "^--file=",
        commandArgs(trailingOnly = FALSE),
        value = TRUE
    )
    if (length(file_arg) == 0) {
        return(NA_character_)
    }
    normalizePath(sub("^--file=", "", file_arg[1]))
}

opts <- parse_args()

if (!is.null(opts[["help"]])) {
    header <- readLines(script_path())
    header <- header[seq_len(which(!grepl("^#", header))[1] - 1)]
    header <- sub("^# ?", "", header[!grepl("^#!", header)])
    header <- header[cumsum(nzchar(header)) > 0]
    cat(header, sep = "\n")
    quit(status = 0)
}

# ---------------------------------------------------------------------------
# Locate the repository
# ---------------------------------------------------------------------------

find_repo_root <- function() {
    candidates <- c(".", "..")
    sp <- script_path()
    if (!is.na(sp)) {
        candidates <- c(dirname(dirname(sp)), candidates)
    }
    for (d in candidates) {
        if (
            file.exists(file.path(d, "DESCRIPTION")) &&
                dir.exists(file.path(d, "data", "ctn"))
        ) {
            return(normalizePath(d))
        }
    }
    stop(
        "Could not locate the surrogatesR repository root (DESCRIPTION and data/ctn)."
    )
}

repo_root <- find_repo_root()

# ---------------------------------------------------------------------------
# Problem presets
# ---------------------------------------------------------------------------

eq5d_week24 <- c(
    "mobility_24",
    "activity_24",
    "pain_24",
    "anxdep_24",
    "health_today_24"
)

presets <- list(
    comp_score_1surr = list(
        outcome = "composite_score",
        surrogates = "initiation_relapse_wk24",
        outcome_observed_in = "all"
    ),
    comp_score_several_surr = list(
        outcome = "composite_score",
        surrogates = c("initiation_relapse_wk24", eq5d_week24),
        outcome_observed_in = "all"
    ),
    relapse24_surr_relapse12 = list(
        outcome = "wk24.relapse_this_week",
        surrogates = "wk12.relapse_this_week",
        outcome_observed_in = "51"
    ),
    custom = list(
        outcome = NULL,
        surrogates = character(0),
        outcome_observed_in = "all"
    )
)

problem <- if (is.null(opts[["problem"]])) {
    "comp_score_1surr"
} else {
    opts[["problem"]]
}
if (!problem %in% names(presets)) {
    stop(
        "Unknown --problem '",
        problem,
        "'. Choose one of: ",
        paste(names(presets), collapse = ", ")
    )
}
preset <- presets[[problem]]

outcome <- if (!is.null(opts[["outcome"]])) {
    opts[["outcome"]]
} else {
    preset$outcome
}
surrogates <- if (!is.null(opts[["surrogates"]])) {
    split_csv(opts[["surrogates"]])
} else {
    preset$surrogates
}
outcome_observed_in <- if (!is.null(opts[["outcome_observed_in"]])) {
    split_csv(opts[["outcome_observed_in"]])
} else {
    preset$outcome_observed_in
}
if (is.null(outcome)) {
    stop("--outcome must be given for --problem=custom")
}
if (length(surrogates) == 0) {
    stop("At least one surrogate is required (--surrogates=a,b,c)")
}

all_analyses <- c("glm_delta", "glm_no_delta", "glm_bootstrap", "ranger")
analyses <- if (!is.null(opts[["analyses"]])) {
    split_csv(opts[["analyses"]])
} else {
    c("glm_delta", "glm_no_delta", "ranger")
}
bad <- setdiff(analyses, all_analyses)
if (length(bad) > 0) {
    stop("Unknown analyses: ", paste(bad, collapse = ", "))
}

study_names <- c("67" = "CTN 67", "51" = "CTN 51")
studies <- if (!is.null(opts[["studies"]])) {
    split_csv(opts[["studies"]])
} else {
    names(study_names)
}

method_labels <- c(
    "AIPW-surrogate-pooled" = "Surrogate with pooling (one-step)",
    "RA-surrogate-pooled" = "Surrogate with pooling (regression adjustment)",
    "AIPW-surrogate-unpooled" = "Surrogate without pooling (one-step)",
    "RA-surrogate-unpooled" = "Surrogate without pooling (regression adjustment)",
    "AIPW-outcome" = "No surrogates (one-step)",
    "RA-outcome" = "No surrogates (regression adjustment)"
)
methods <- if (!is.null(opts[["methods"]])) {
    split_csv(opts[["methods"]])
} else {
    names(method_labels)
}
bad <- setdiff(methods, names(method_labels))
if (length(bad) > 0) {
    stop("Unknown methods: ", paste(bad, collapse = ", "))
}

analysis_labels <- c(
    "glm_delta" = "GLM + delta method",
    "glm_no_delta" = "GLM (no delta method)",
    "glm_bootstrap" = "GLM + Bayesian bootstrap",
    "ranger" = "Ranger"
)

family_name <- if (is.null(opts[["family"]])) {
    "quasibinomial"
} else {
    opts[["family"]]
}
surrogate_dr_mode <- if (is.null(opts[["surrogate_dr"]])) {
    "exposure_plus_surrogates"
} else {
    opts[["surrogate_dr"]]
}
if (
    !surrogate_dr_mode %in% c("exposure_plus_surrogates", "exposure", "package")
) {
    stop(
        "--surrogate_dr must be one of exposure_plus_surrogates, exposure, package"
    )
}
surrogate_dr_covariates <- split_csv(opts[["surrogate_dr_covariates"]])
if (length(surrogate_dr_covariates) > 0) {
    surrogate_dr_mode <- "custom"
}
require_surrogate <- as_flag(opts[["require_surrogate"]], FALSE)
baseline_missing_indicator <- as_flag(
    opts[["baseline_missing_indicator"]],
    FALSE
)
min_pattern_n <- if (is.null(opts[["min_pattern_n"]])) {
    0L
} else {
    as.integer(opts[["min_pattern_n"]])
}
num_trees <- if (is.null(opts[["num_trees"]])) {
    500L
} else {
    as.integer(opts[["num_trees"]])
}
equal_case_weights <- as_flag(opts[["equal_case_weights"]], TRUE)
n_boot <- if (is.null(opts[["n_boot"]])) 500L else as.integer(opts[["n_boot"]])
seed <- if (is.null(opts[["seed"]])) 42L else as.integer(opts[["seed"]])
tag <- if (is.null(opts[["tag"]])) "" else paste0("_", opts[["tag"]])
out_dir <- if (is.null(opts[["out_dir"]])) {
    file.path(repo_root, "paper_ctn", "results")
} else {
    opts[["out_dir"]]
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Data preparation
# ---------------------------------------------------------------------------

x_cols <- c(
    "sex",
    "age",
    "xrace",
    "edu",
    "mar",
    "alcdisorder",
    "cocdisorder",
    "hasBrainDamage",
    "hasEpilepsy",
    "hasSchiz",
    "hasBipolar",
    "hasAnxPan",
    "hasMajorDep",
    "ivdrug",
    "bamphetamine30_base",
    "bcannabis30_base",
    "bbenzo30_base",
    "mobility_00",
    "selfcare_00",
    "activity_00",
    "pain_00",
    "anxdep_00",
    "health_today_00",
    "composite_score_wk00",
    "composite_score_wk00_observed"
)
if (!baseline_missing_indicator) {
    x_cols <- setdiff(x_cols, "composite_score_wk00_observed")
}
exposure_covariates <- if (is.null(opts[["exposure_covariates"]])) {
    x_cols[1:5]
} else if (opts[["exposure_covariates"]] == "all") {
    x_cols
} else {
    split_csv(opts[["exposure_covariates"]])
}

data_path <- if (is.null(opts[["data"]])) {
    file.path(
        repo_root,
        "data",
        "ctn",
        "harmonized_51_67_01312025_factored.rds"
    )
} else {
    opts[["data"]]
}
df_raw <- readRDS(data_path) |> as_tibble()

missing_cols <- setdiff(
    c(outcome, surrogates, setdiff(x_cols, "composite_score_wk00_observed")),
    names(df_raw)
)
if (length(missing_cols) > 0) {
    stop(
        "Columns not found in the data: ",
        paste(missing_cols, collapse = ", ")
    )
}

observed_cols <- unique(c(surrogates, outcome, "composite_score_wk00"))
observed_cols <- setdiff(observed_cols, "composite_score_wk00_observed")
surrogates_observed <- paste0(surrogates, "_observed")

df <- df_raw |>
    mutate(
        # Naltrexone (A = 1) vs. buprenorphine / treatment as usual (A = 0)
        A = as.numeric(medicine_assigned == "nal"),
        # Observation indicators are computed from the raw data, before any
        # imputation or NA-level recoding below.
        across(
            all_of(observed_cols),
            .fns = list(observed = ~ !is.na(.x)),
            .names = "{.col}_observed"
        ),
        composite_score_wk00 = coalesce(composite_score_wk00, 0.2),
        mobility_00 = forcats::fct_collapse(
            mobility_00,
            Some_Major = c("2", "3")
        ),
        activity_00 = forcats::fct_collapse(
            activity_00,
            Some_Major = c("2", "3")
        ),
        pain_00 = forcats::fct_collapse(pain_00, Some_Major = c("2", "3")),
        ivdrug = addNA(ivdrug)
    )

# Optionally coarsen rare surrogate missingness patterns. A participant whose
# pattern occurs fewer than min_pattern_n times is moved to the most informative
# common pattern nested within theirs (most surrogates retained, ties broken by
# frequency): the surrogates that distinguish the two are set to missing, as if
# that questionnaire had not been returned, and the rest are kept. If no common
# pattern is nested within theirs, all surrogates are masked. Left alone, rare
# patterns support per-pattern density ratio fits on a handful of observations.
surrogate_pattern <- function(d) {
    do.call(
        paste0,
        lapply(surrogates_observed, function(col) as.integer(d[[col]]))
    )
}
pattern_bits <- function(p) as.integer(strsplit(p, "")[[1]])
n_masked <- 0L
mask_log <- character(0)
if (min_pattern_n > 0) {
    pattern <- surrogate_pattern(df)
    counts <- table(pattern)
    common <- names(counts)[counts >= min_pattern_n]
    rare_patterns <- names(counts)[counts < min_pattern_n]
    for (p in rare_patterns) {
        bits <- pattern_bits(p)
        nested <- Filter(function(q) all(pattern_bits(q) <= bits), common)
        target <- if (length(nested) == 0) {
            strrep("0", length(surrogates))
        } else {
            score <- vapply(
                nested,
                function(q) {
                    sum(pattern_bits(q)) + counts[[q]] / (sum(counts) + 1)
                },
                numeric(1)
            )
            nested[which.max(score)]
        }
        rows <- pattern == p
        drop <- which(bits == 1 & pattern_bits(target) == 0)
        for (j in drop) {
            df[[surrogates_observed[j]]][rows] <- FALSE
            df[[surrogates[j]]][rows] <- NA
        }
        n_masked <- n_masked + sum(rows)
        mask_log <- c(
            mask_log,
            sprintf(
                "%s (n=%d) -> %s, masked: %s",
                p,
                sum(rows),
                target,
                if (length(drop) > 0) {
                    paste(surrogates[drop], collapse = ",")
                } else {
                    "none"
                }
            )
        )
    }
}

# Surrogate columns must contain no NA when passed to glm()/ranger(): factor
# and character surrogates get an explicit NA level, numeric ones are median-
# imputed. Rows with a missing surrogate carry zero weight in (or are masked
# out of) every fit that uses it, so the filled value never matters.
for (col in surrogates) {
    x <- df[[col]]
    if (is.character(x)) {
        x <- factor(x)
    }
    if (is.factor(x)) {
        x <- addNA(x, ifany = TRUE)
    } else if (is.numeric(x) && anyNA(x)) {
        x[is.na(x)] <- median(x, na.rm = TRUE)
    }
    df[[col]] <- x
}

# Week-24 EQ-5D items are handled as in the original analysis whether or not
# they are used as surrogates.
df <- df |>
    mutate(
        across(
            all_of(c(
                "mobility_24",
                "selfcare_24",
                "activity_24",
                "pain_24",
                "anxdep_24"
            )),
            addNA
        ),
        health_today_24 = coalesce(
            health_today_24,
            median(health_today_24, na.rm = TRUE)
        )
    )

# Binary factor outcomes (e.g. wk24.relapse_this_week) become numeric 0/1
if (is.factor(df[[outcome]])) {
    if (nlevels(df[[outcome]]) != 2) {
        stop("Factor outcome '", outcome, "' must have exactly two levels")
    }
    df[[outcome]] <- as.numeric(df[[outcome]]) - 1
}

outcome_observed_col <- paste0(outcome, "_observed")
outcome_indicator <- df[[outcome_observed_col]]
if (!identical(outcome_observed_in, "all")) {
    outcome_indicator <- outcome_indicator &
        (as.character(df$project) %in% outcome_observed_in)
}
df$outcome_indicator___ <- outcome_indicator

# Rows without an observed outcome carry zero weight in every outcome fit, so
# the value stored there is inert, but gaussian glm() needs it to be non-missing.
df[[outcome]][is.na(df[[outcome]])] <- 0

df$any_surrogate_observed___ <- Reduce(
    `|`,
    lapply(surrogates_observed, function(col) df[[col]])
)

surrogate_indicator <- if (require_surrogate) {
    df$any_surrogate_observed___
} else {
    rep(TRUE, nrow(df))
}

# ---------------------------------------------------------------------------
# Formulas
# ---------------------------------------------------------------------------

exposure.formula <- reformulate(exposure_covariates, response = "A")
outcome.formula <- reformulate(x_cols, response = outcome)
surrogate.formula <- reformulate(c(x_cols, surrogates), response = outcome)
surrogate.dr.formula <- switch(
    surrogate_dr_mode,
    exposure_plus_surrogates = reformulate(c(exposure_covariates, surrogates)),
    exposure = reformulate(exposure_covariates),
    custom = reformulate(surrogate_dr_covariates),
    package = NULL
)
surrogate.indicator.cols <- list(
    column = surrogates,
    indicator = surrogates_observed
)

# ---------------------------------------------------------------------------
# Report the configuration
# ---------------------------------------------------------------------------

fmt_formula <- function(f) {
    if (is.null(f)) {
        "<package default>"
    } else {
        paste(deparse(f, width.cutoff = 500), collapse = "")
    }
}

n_by_study <- table(df$project)
n_outcome_by_study <- tapply(df$outcome_indicator___, df$project, sum)
n_surr_by_study <- tapply(df$any_surrogate_observed___, df$project, sum)
pattern_counts <- table(surrogate_pattern(df))

settings_lines <- c(
    sprintf(
        "Run date:                 %s",
        format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    ),
    sprintf(
        "surrogatesR version:      %s",
        as.character(utils::packageVersion("surrogatesR"))
    ),
    sprintf("Data file:                %s", data_path),
    sprintf("Problem:                  %s", problem),
    sprintf("Outcome:                  %s", outcome),
    sprintf("Outcome family:           %s", family_name),
    sprintf(
        "Outcome observed in:      %s",
        paste(outcome_observed_in, collapse = ", ")
    ),
    sprintf("Surrogates:               %s", paste(surrogates, collapse = ", ")),
    sprintf("Require surrogate (2nd stage): %s", require_surrogate),
    sprintf(
        "Baseline-missing indicator in outcome models: %s",
        baseline_missing_indicator
    ),
    sprintf(
        "Min pattern size:         %d (%d participants coarsened)",
        min_pattern_n,
        n_masked
    ),
    sprintf(
        "Rare patterns coarsened:  %s",
        if (length(mask_log) > 0) paste(mask_log, collapse = "; ") else "none"
    ),
    sprintf("Studies (targets):        %s", paste(studies, collapse = ", ")),
    sprintf("Methods:                  %s", paste(methods, collapse = ", ")),
    sprintf("Analyses:                 %s", paste(analyses, collapse = ", ")),
    sprintf("Exposure formula:         %s", fmt_formula(exposure.formula)),
    sprintf("Outcome formula:          %s", fmt_formula(outcome.formula)),
    sprintf("Surrogate formula:        %s", fmt_formula(surrogate.formula)),
    sprintf(
        "First-stage DR formula:   %s [%s]",
        fmt_formula(surrogate.dr.formula),
        surrogate_dr_mode
    ),
    sprintf(
        "Ranger trees:             %d (equal_case_weights = %s)",
        num_trees,
        equal_case_weights
    ),
    sprintf("Bootstrap replicates:     %d", n_boot),
    sprintf("Seed:                     %d", seed),
    "",
    sprintf(
        "Rows by study:            %s",
        paste(names(n_by_study), n_by_study, sep = "=", collapse = ", ")
    ),
    sprintf(
        "Outcome observed by study:%s",
        paste(
            names(n_outcome_by_study),
            n_outcome_by_study,
            sep = "=",
            collapse = ", "
        )
    ),
    sprintf(
        "Any surrogate by study:   %s",
        paste(
            names(n_surr_by_study),
            n_surr_by_study,
            sep = "=",
            collapse = ", "
        )
    ),
    sprintf(
        "Surrogate patterns (%s): %s",
        paste(surrogates, collapse = ","),
        paste(names(pattern_counts), pattern_counts, sep = "=", collapse = ", ")
    )
)
cat(paste(settings_lines, collapse = "\n"), "\n\n")

# ---------------------------------------------------------------------------
# Estimation helpers
# ---------------------------------------------------------------------------

run_teffects <- function(
    study_id,
    method,
    model_method = "glm",
    use_delta_method = TRUE,
    weights = NULL,
    ...
) {
    args <- list(
        exposure.formula = exposure.formula,
        outcome.formula = outcome.formula,
        surrogate.formula = surrogate.formula,
        surrogate.dr.formula = surrogate.dr.formula,
        outcome.family = family_name,
        outcome.indicator = df$outcome_indicator___,
        sample.indicator = as.character(df$project) == study_id,
        surrogate.indicator = surrogate_indicator,
        surrogate.indicator.cols = surrogate.indicator.cols,
        data = df,
        method = method,
        model_method = model_method,
        use_delta_method = use_delta_method,
        ...
    )
    if (!is.null(weights)) {
        args$weights <- weights
    }
    do.call(teffects, args)
}

# Largest density ratio over the observations that carry it, as an overlap
# diagnostic. Second stage: model$dr; first stage: per-pattern surrogate models.
max_density_ratio <- function(res, stage) {
    vals <- c()
    for (arm in c("model1", "model0")) {
        model <- res[[arm]]
        if (stage == 2 && !is.null(model$dr)) {
            keep <- model$dr$denominator_weights > 0
            vals <- c(vals, model$dr$fitted.values[keep])
        }
        if (stage == 1 && !is.null(model$surrogate_models)) {
            for (sm in model$surrogate_models) {
                if (!is.null(sm$dr)) {
                    keep <- sm$dr$denominator_weights > 0
                    vals <- c(vals, sm$dr$fitted.values[keep])
                }
            }
        }
    }
    if (length(vals) == 0) NA_real_ else max(vals, na.rm = TRUE)
}

bayesian_bootstrap <- function(study_id, method) {
    study_indices <- split(seq_len(nrow(df)), df$project)
    estimates <- vapply(
        seq_len(n_boot),
        function(b) {
            w <- numeric(nrow(df))
            for (idx in study_indices) {
                g <- rgamma(length(idx), shape = 1, rate = 1)
                w[idx] <- g / sum(g) * length(idx)
            }
            tryCatch(
                suppressWarnings(unname(run_teffects(
                    study_id,
                    method,
                    "glm",
                    use_delta_method = FALSE,
                    weights = w
                )$coefs[1])),
                error = function(e) NA_real_
            )
        },
        numeric(1)
    )
    list(
        ci_low = unname(quantile(estimates, 0.025, na.rm = TRUE)),
        ci_high = unname(quantile(estimates, 0.975, na.rm = TRUE)),
        std_error = sd(estimates, na.rm = TRUE),
        n_failures = sum(is.na(estimates))
    )
}

empty_row <- function() {
    list(
        estimate = NA_real_,
        std_error = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        max_dr2 = NA_real_,
        max_dr1 = NA_real_,
        boot_failures = NA_integer_,
        n_warnings = 0L,
        warnings = NA_character_,
        error = NA_character_
    )
}

run_one <- function(study, method, analysis) {
    out <- empty_row()
    warn_msgs <- character(0)
    fit <- tryCatch(
        withCallingHandlers(
            switch(
                analysis,
                glm_delta = run_teffects(
                    study,
                    method,
                    "glm",
                    use_delta_method = TRUE
                ),
                glm_no_delta = run_teffects(
                    study,
                    method,
                    "glm",
                    use_delta_method = FALSE
                ),
                glm_bootstrap = run_teffects(
                    study,
                    method,
                    "glm",
                    use_delta_method = FALSE
                ),
                ranger = run_teffects(
                    study,
                    method,
                    "ranger",
                    use_delta_method = FALSE,
                    num.trees = num_trees,
                    equal_case_weights = equal_case_weights
                )
            ),
            warning = function(w) {
                warn_msgs <<- c(warn_msgs, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ),
        error = function(e) e
    )
    out$n_warnings <- length(warn_msgs)
    if (length(warn_msgs) > 0) {
        tab <- table(warn_msgs)
        out$warnings <- paste(
            sprintf("%s (x%d)", names(tab), tab),
            collapse = " | "
        )
    }
    if (inherits(fit, "error")) {
        out$error <- conditionMessage(fit)
        return(out)
    }
    out$estimate <- unname(fit$coefs[1])
    out$std_error <- unname(fit$std.err[1])
    out$max_dr2 <- max_density_ratio(fit, 2)
    out$max_dr1 <- max_density_ratio(fit, 1)
    if (analysis == "glm_bootstrap") {
        boot <- bayesian_bootstrap(study, method)
        out$std_error <- boot$std_error
        out$ci_low <- boot$ci_low
        out$ci_high <- boot$ci_high
        out$boot_failures <- boot$n_failures
    } else {
        out$ci_low <- out$estimate - qnorm(0.975) * out$std_error
        out$ci_high <- out$estimate + qnorm(0.975) * out$std_error
    }
    out
}

# ---------------------------------------------------------------------------
# Run the grid
# ---------------------------------------------------------------------------

grid <- expand.grid(
    study = studies,
    method = methods,
    analysis = analyses,
    stringsAsFactors = FALSE
) |>
    as_tibble()

set.seed(seed)
cat(sprintf("Running %d fits...\n", nrow(grid)))
rows <- vector("list", nrow(grid))
for (j in seq_len(nrow(grid))) {
    t0 <- Sys.time()
    r <- run_one(grid$study[j], grid$method[j], grid$analysis[j])
    r$seconds <- as.numeric(Sys.time() - t0, units = "secs")
    status <- if (!is.na(r$error)) {
        paste("ERROR:", r$error)
    } else {
        sprintf(
            "est=%8.4f  se=%7.4f  [%7.4f, %7.4f]",
            r$estimate,
            r$std_error,
            r$ci_low,
            r$ci_high
        )
    }
    if (!is.na(r$max_dr2)) {
        status <- paste0(status, sprintf("  maxDR2=%.3g", r$max_dr2))
    }
    if (!is.na(r$max_dr1)) {
        status <- paste0(status, sprintf("  maxDR1=%.3g", r$max_dr1))
    }
    if (r$n_warnings > 0) {
        status <- paste0(status, sprintf("  (%d warnings)", r$n_warnings))
    }
    cat(sprintf(
        "  [%2d/%d] %-6s %-24s %-13s %5.1fs  %s\n",
        j,
        nrow(grid),
        paste0("CTN", grid$study[j]),
        grid$method[j],
        grid$analysis[j],
        r$seconds,
        status
    ))
    rows[[j]] <- as_tibble(r)
}

results <- bind_cols(grid, bind_rows(rows)) |>
    mutate(
        problem = problem,
        outcome = outcome,
        surrogates = paste(surrogates, collapse = ","),
        study_label = factor(study_names[study], levels = study_names),
        method_label = factor(method_labels[method], levels = method_labels),
        analysis_label = factor(
            analysis_labels[analysis],
            levels = analysis_labels
        )
    ) |>
    relocate(problem, outcome, surrogates)

# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

base_name <- paste0(problem, tag)
csv_path <- file.path(out_dir, paste0(base_name, ".csv"))
write.csv(results, csv_path, row.names = FALSE)
cat(sprintf("\nSaved results to %s\n", csv_path))

if (requireNamespace("arrow", quietly = TRUE)) {
    parquet_path <- file.path(out_dir, paste0(base_name, ".parquet"))
    arrow::write_parquet(results, parquet_path)
    cat(sprintf("Saved results to %s\n", parquet_path))
}

settings_path <- file.path(out_dir, paste0(base_name, "_settings.txt"))
writeLines(
    c(
        settings_lines,
        "",
        "Command line:",
        paste(commandArgs(trailingOnly = TRUE), collapse = " ")
    ),
    settings_path
)
cat(sprintf("Saved settings to %s\n", settings_path))

cat("\nResults:\n")
results |>
    select(
        study_label,
        method_label,
        analysis_label,
        estimate,
        std_error,
        ci_low,
        ci_high,
        max_dr2,
        max_dr1,
        n_warnings,
        error
    ) |>
    mutate(across(where(is.numeric), ~ signif(.x, 4))) |>
    as.data.frame() |>
    print(row.names = FALSE)
