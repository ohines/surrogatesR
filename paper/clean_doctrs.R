library(dplyr)

# Default Directory if data is downloaded using NDA tools
# https://github.com/NDAR/nda-tools
# Modify as needed
data_2091_dir <- path.expand("~/NDA/nda-tools/downloadcmd/packages/1240352")
out_dir <- "Data"

# Columns to ignore when reading in data
ignore_cols <- c(
    "src_subject_id",
    "dataset_id",
    "collection_title",
    "collection_id"
)

read_dctrs_file <- function(filename, col_types = NULL) {
    file <- file.path(data_2091_dir, filename)
    vars <- readr::read_tsv(file, n_max = 1, show_col_types = FALSE, )
    readr::read_tsv(
        file,
        skip = 2,
        col_names = names(vars),
        col_types = col_types,
        show_col_types = FALSE,
    ) |>
        select(-any_of(ignore_cols), -ends_with("01_id"), )
}

filter_na_cols <- function(df) {
    df |> select_if(function(x) !all(is.na(x)))
}

follow_up_suffix <- ".fllwp"
baseline_suffix <- ".bsln"
difference_suffix <- ".diff"
follow_up_baseline_suffix <- c(follow_up_suffix, baseline_suffix)

add_difference_col <- function(df, col_prefix) {
    follow_up_col <- paste0(col_prefix, follow_up_suffix)
    baseline_col <- paste0(col_prefix, baseline_suffix)
    difference_col <- paste0(col_prefix, difference_suffix)

    if (all(c(follow_up_col, baseline_col) %in% names(df))) {
        df |>
            mutate(
                !!difference_col := .data[[follow_up_col]] -
                    .data[[baseline_col]]
            )
    } else {
        df
    }
}

pkey <- c("subjectkey") # Primary key for joining
outcome_cols <- c(
    "wcst_persev_errors",
    "wcst_percent_conceptual",
    "wcst_percent_concep_scaled",
    "wcst_nonpersev_errors",
    "wcst_categories",
    "fas_n_responses",
    "rses_total",
    "sbs_total",
    "sbs_posturing",
    "sbs_other_behaviors",
    "scoring_vocabulary_scaled",
    "scoring_vocabulary_raw",
    "scoring_digitspan_scaled",
    "scoring_digitspan_raw",
    "bprs_total",
    "bprs_unus",
    "bprs_hall",
    "panss_total",
    "tmta_comp_raw"
)

demod <- read_dctrs_file("demod01.txt") |>
    filter_na_cols() |>
    select(-c("pt_race_orig", "ethnicity")) |>
    # recode treatment
    mutate(study_condition = 2 - study_condition) #1: CR

qolfx <- read_dctrs_file("qolfx01.txt")

qolfx_baseline <- qolfx |> filter(time_point == 10) |> filter_na_cols()

qolfx_followup <- qolfx |>
    filter(time_point == 41) |>
    select(any_of(c(pkey, "days_baseline", outcome_cols)))

# Issue inferring this column type, so specify it
cog_col_types <- readr::cols(wr_totalrawscore = "i", )
cog <- read_dctrs_file("cog01.txt", cog_col_types)

cog_baseline <- cog |> filter(time_point == 10) |> filter_na_cols()

cog_followup <- cog |>
    filter(time_point == 41) |>
    select(any_of(c(pkey, "days_baseline", outcome_cols)))

saps_sans <- read_dctrs_file("saps_sans01.txt")

saps_sans_baseline <- saps_sans |> filter(time_point == 10) |> filter_na_cols()

bprs <- read_dctrs_file("bprs01.txt")

bprs_baseline <- bprs |> filter(time_point == 10) |> filter_na_cols()

bprs_followup <- bprs |>
    filter(time_point == 41) |>
    select(any_of(c(pkey, "days_baseline", outcome_cols)))

panss <- read_dctrs_file("panss01.txt")

panss_screening <- panss |> filter(time_point == 5) |> filter_na_cols()

panss_baseline <- panss |> filter(time_point == 10) |> filter_na_cols()

panss_followup <- panss |>
    filter(time_point == 41) |>
    select(any_of(c(pkey, "days_baseline", outcome_cols)))

# Join all data frames together
drop_baseline_cols <- c(
    "study_id",
    "study_condition",
    "time_point",
    "days_baseline"
)
factor_cols <- c(
    "sex",
    "study_id",
    "pt_marital_orig",
    "das1ms",
    "father_edu_cat",
    "father_edu_cat_orig",
    "mother_edu_cat",
    "father_edu_cat_orig",
    "pt_edu_cat",
    "pt_edu_cat_orig",
    "day_cat"
)

df_joint_2091 <- demod |>
    full_join(select(qolfx_baseline, -any_of(drop_baseline_cols)), by = pkey) |>
    full_join(
        select(qolfx_followup, -days_baseline),
        by = pkey,
        suffix = follow_up_baseline_suffix
    ) |>
    left_join(
        select(
            cog_baseline,
            -any_of(c(
                drop_baseline_cols,
                "wcst_method",
                "wais_version",
                "nart_piqest",
                "nart_viqest",
                "fas_adj_score",
                "scoring_digitspan_scaled",
                "scoring_vocabulary_scaled",
                "lns_tscore",
                "wcst_percent_concep_scaled"
            ))
        ),
        by = pkey
    ) |>
    full_join(
        select(cog_followup, -days_baseline),
        by = pkey,
        suffix = follow_up_baseline_suffix
    ) |>
    left_join(
        select(saps_sans_baseline, -any_of(drop_baseline_cols)),
        by = pkey
    ) |>
    left_join(select(bprs_baseline, -any_of(drop_baseline_cols)), by = pkey) |>
    full_join(
        select(bprs_followup, -days_baseline),
        by = pkey,
        suffix = follow_up_baseline_suffix
    ) |>
    left_join(select(panss_baseline, -any_of(drop_baseline_cols)), by = pkey) |>
    full_join(
        select(panss_followup, -days_baseline),
        by = pkey,
        suffix = follow_up_baseline_suffix
    ) |>
    mutate(across(any_of(factor_cols), as.factor)) |>
    # There are no float cols in the data so convert to integers
    mutate_if(is.numeric, as.integer)

for (col in outcome_cols) {
    df_joint_2091 <- add_difference_col(df_joint_2091, col)
}

arrow::write_parquet(df_joint_2091, file.path(out_dir, "joint_2091.parquet"))
