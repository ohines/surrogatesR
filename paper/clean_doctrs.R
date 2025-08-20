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
    vars <- readr::read_tsv(
        file,
        n_max = 1,
        show_col_types = FALSE,
    )
    readr::read_tsv(
        file,
        skip = 2,
        col_names = names(vars),
        col_types = col_types,
        show_col_types = FALSE,
    ) |>
        dplyr::select(
            -dplyr::any_of(ignore_cols),
            -dplyr::ends_with("01_id"),
        )
}

filter_na_cols <- function(df) {
    df |> dplyr::select_if(function(x) !all(is.na(x)))
}

demod <- read_dctrs_file("demod01.txt") |>
    filter_na_cols() |>
    dplyr::select(-c(pt_race_orig, ethnicity)) |>
    # recode treatment
    dplyr::mutate(study_condition = 2 - study_condition) #1: CR

qolfx <- read_dctrs_file("qolfx01.txt")

qolfx_baseline <- qolfx |> dplyr::filter(time_point == 10) |> filter_na_cols()

qolfx_followup <- qolfx |>
    dplyr::filter(time_point == 41) |>
    dplyr::select(subjectkey, rses_total, sbs_total, days_baseline)

# Issue inferring this column type, so specify it
cog_col_types <- readr::cols(
    wr_totalrawscore = "i",
)
cog <- read_dctrs_file("cog01.txt", cog_col_types)

cog_baseline <- cog |> dplyr::filter(time_point == 10) |> filter_na_cols()

cog_followup <- cog |>
    dplyr::filter(time_point == 41) |>
    dplyr::select(subjectkey, wcst_persev_errors, days_baseline)

saps_sans <- read_dctrs_file("saps_sans01.txt")

saps_sans_baseline <- saps_sans |>
    dplyr::filter(time_point == 10) |>
    filter_na_cols()

bprs <- read_dctrs_file("bprs01.txt")

bprs_baseline <- bprs |> dplyr::filter(time_point == 10) |> filter_na_cols()

bprs_followup <- bprs |>
    dplyr::filter(time_point == 41) |>
    dplyr::select(subjectkey, bprs_total, days_baseline)

panss <- read_dctrs_file("panss01.txt")

panss_screening <- panss |> dplyr::filter(time_point == 5) |> filter_na_cols()

panss_baseline <- panss |> dplyr::filter(time_point == 10) |> filter_na_cols()

panss_followup <- panss |>
    dplyr::filter(time_point == 41) |>
    dplyr::select(subjectkey, panss_total, days_baseline)

# Join all data frames together
pkey <- c("subjectkey") # Primary key for joining
follow_up_baseline_suffix <- c(".fllwp", ".bsln")
drop_baseline_cols <- c(
    "study_id",
    "study_condition",
    "time_point",
    "days_baseline"
)

df_joint_2091 <- demod |>
    dplyr::full_join(
        dplyr::select(qolfx_baseline, -dplyr::any_of(drop_baseline_cols)),
        by = pkey
    ) |>
    dplyr::full_join(
        dplyr::select(qolfx_followup, -days_baseline),
        by = pkey,
        suffix = follow_up_baseline_suffix
    ) |>
    dplyr::left_join(
        dplyr::select(
            cog_baseline,
            -dplyr::any_of(
                c(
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
                )
            )
        ),
        by = pkey
    ) |>
    dplyr::left_join(
        dplyr::select(saps_sans_baseline, -dplyr::any_of(drop_baseline_cols)),
        by = pkey
    ) |>
    dplyr::left_join(
        dplyr::select(bprs_baseline, -dplyr::any_of(drop_baseline_cols)),
        by = pkey
    ) |>
    dplyr::full_join(
        dplyr::select(bprs_followup, -days_baseline),
        by = pkey,
        suffix = follow_up_baseline_suffix
    ) |>
    dplyr::left_join(
        dplyr::select(panss_baseline, -dplyr::any_of(drop_baseline_cols)),
        by = pkey
    ) |>
    dplyr::full_join(
        dplyr::select(panss_followup, -days_baseline),
        by = pkey,
        suffix = follow_up_baseline_suffix
    )

arrow::write_parquet(df_joint_2091, file.path(out_dir, "joint_2091.parquet"))
