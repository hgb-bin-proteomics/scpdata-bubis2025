#!/usr/bin/env Rscript

library(tidyverse)
library(glue)
library(scp)

# ---------- constants ----------

NAN_CHARACTERS <- c("", "NA", "NAN", "NULL", "None", "Unknown", "Filtered")

# ---------- helper functions ----------

#' Extracts the RAW file name from a quantification column name
#'
#' @param col_name The column name/value (type: string).
#' @returns The RAW file name (type: string).
#' @examples
#' source("lib/util.R")
#' col_name <- "[1] 20240614_Astral_Neo6_TH026_AU25_DI_run69p2_A549_50SPD_A21.raw.PEP.Quantity"
#' (raw_file_name <- get_raw_file_name(col_name))
#' # [1] 20240614_Astral_Neo6_TH026_AU25_DI_run69p2_A549_50SPD_A21.raw
get_raw_file_name <- function(col_name) {
  id_file_str <- stringr::str_split_1(col_name, "[:space:]")
  if (length(id_file_str) != 2) {
    stop("Failed to parse column ID and column name!", call. = FALSE)
  }

  file_str <- id_file_str[2]
  file_stem_extension <- stringr::str_split_1(file_str, ".raw")
  if (length(file_stem_extension) != 2) {
    stop("Failed to parse file name and extension!", call. = FALSE)
  }

  file_stem <- file_stem_extension[1]
  as.character(glue("{file_stem}.raw"))
}

#' Extracts the quantification column names from a Spectronaut result table
#'
#' @param data The Spectronaut result table (type: tibble).
#' @param pattern The regex pattern used to find the quantification columns
#'   (type: string).
#' @returns The Spectronaut quantification column names (type: character vector).
#' @examples
#' source("lib/util.R")
#' data <- read_data_single("data/PXD064564/JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_MBR_Report_Protein_JB_Pivot.tsv.xz")
#' (quant_cols <- get_quant_cols(data))
#' # [1] "[1] 20231123_DIA_240k_20Th_40ms_FAIMSCV-48_gas3p8_blank_F10.raw.PG.Quantity"
#' # [2] "[2] 20231123_DIA_240k_20Th_40ms_FAIMSCV-48_gas3p8_blank_G10.raw.PG.Quantity"
#' # [3] "[3] 20231123_DIA_240k_20Th_40ms_FAIMSCV-48_gas3p8_blank_H10.raw.PG.Quantity"
#' # [4] "[4] 20231123_DIA_240k_20Th_40ms_FAIMSCV-48_gas3p8_blank_I10.raw.PG.Quantity"
get_quant_cols <- function(data, pattern = "\\.Quantity") {
  if (!is_tibble(data)) {
    stop("Parameter 'data' needs to be a tibble!", call. = FALSE)
  }

  colnames(data)[grep(pattern, colnames(data))]
}

#' Extracts the quantification data from a Spectronaut result table
#'
#' @param data The Spectronaut result table (type: tibble).
#' @param pattern The regex pattern used to find the quantification columns
#'   (type: string).
#' @param rownames_col The column that should be used as rownames of the
#'   quantification matrix (type: string).
#'   Defaults to `NULL` (a numeric index is used).
#' @returns The Spectronaut quantification data (type: matrix).
#' @examples
#' source("lib/util.R")
#' data <- read_data_single("data/PXD064564/JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz")
#' quant_data <- get_quant_data_table(data, rownames_col = "PG.ProteinGroups")
#' dim(quant_data)
#' # [1] 3456   33
get_quant_data_table <- function(
  data,
  pattern = "\\.Quantity",
  rownames_col = NULL
) {
  if (!is_tibble(data)) {
    stop("Parameter 'data' needs to be a tibble!", call. = FALSE)
  }

  quant_cols <- get_quant_cols(data, pattern)
  raw_file_names <- c()
  for (quant_col in quant_cols) {
    raw_file_names <- append(raw_file_names, get_raw_file_name(quant_col))
  }

  quant_data <- as.matrix(data[, quant_cols])

  if (is.null(rownames_col)) {
    base::rownames(quant_data) <- seq_len(nrow(quant_data))
  } else {
    if (nrow(unique(data[, rownames_col])) != nrow(data[, rownames_col])) {
      stop("Rownames column contains non-unique entries", call. = FALSE)
    }
    base::rownames(quant_data) <- dplyr::pull(data, rownames_col)
  }

  if (length(unique(raw_file_names)) != length(raw_file_names)) {
    stop(
      "Found non-unique RAW file/sample name. Can't create valid column data!",
      call. = FALSE
    )
  }
  base::colnames(quant_data) <- raw_file_names

  quant_data
}

#' Extracts meta data from a column/RAW file name based on the naming convention
#' of the Proteomics Tech Hub/Institute of Molecular Pathology.
#'
#' @param col_name The column/RAW file name (type: string).
#' @returns The meta data (type: list).
#' @examples
#' source("lib/util.R")
#' col_name <- "[1] 20240614_Astral_Neo6_TH026_AU25_DI_run69p2_A549_50SPD_A21.raw.PEP.Quantity"
#' (meta_data <- get_meta_data_from_name(col_name))
#' # $raw_file_name
#' # [1] "20240614_Astral_Neo6_TH026_AU25_DI_run69p2_A549_50SPD_A21.raw"
#' # $acquisition_date
#' # [1] "2024-06-14"
#' # $mass_spectrometer
#' # [1] "Astral"
#' # $lc_id
#' # [1] "Neo6"
#' # $column_id
#' # [1] "TH026"
#' # $column_type_length
#' # [1] "AU25"
#' # $technique
#' # [1] "DI"
#' # $experiment_id
#' # [1] "run69p2"
#' # $cell_type
#' # [1] "A549"
#' # $gradient_length
#' # [1] "50SPD"
#' # $well_position
#' # [1] "A21"
get_meta_data_from_name <- function(col_name) {
  id_file_str <- stringr::str_split_1(col_name, "[:space:]")
  if (length(id_file_str) != 2) {
    stop("Failed to parse column ID and column name!", call. = FALSE)
  }

  file_str <- id_file_str[2]
  file_stem_extension <- stringr::str_split_1(file_str, ".raw")
  if (length(file_stem_extension) != 2) {
    stop("Failed to parse file name and extension!", call. = FALSE)
  }

  file_stem <- file_stem_extension[1]
  meta_data <- stringr::str_split_1(file_stem, "_")
  if (length(meta_data) != 10) {
    stop("Failed to parse meta data from file name!", call. = FALSE)
  }

  annotated_meta_data <- list(
    raw_file_name = as.character(glue("{file_stem}.raw")),
    acquisition_date = lubridate::ymd(meta_data[1]),
    mass_spectrometer = meta_data[2],
    lc_id = meta_data[3],
    column_id = meta_data[4],
    column_type_length = meta_data[5],
    technique = meta_data[6],
    experiment_id = meta_data[7],
    cell_type = meta_data[8],
    gradient_length = meta_data[9],
    well_position = meta_data[10]
  )

  annotated_meta_data
}

#' Extracts the column data from a Spectronaut result table
#'
#' @param data The Spectronaut result table (type: tibble).
#' @param pattern The regex pattern used to find the quantification columns
#'   (type: string).
#'   Used to extract meta data and build the column data.
#' @returns The Spectronaut column data (type: data.frame).
#' @examples
#' source("lib/util.R")
#' data <- read_data_single("data/PXD049412/20240701_100039_MM_run62p2_revision_50SPD_25cmIO_all_MEpergroup_Proteins.tsv.xz")
#' col_data <- get_col_data_table(data)
#' dim(col_data)
#' # [1] 50 11
get_col_data_table <- function(data, pattern = "\\.Quantity") {
  if (!is_tibble(data)) {
    stop("Parameter 'data' needs to be a tibble!", call. = FALSE)
  }
  quant_cols <- get_quant_cols(data, pattern)

  raw_file_names <- c()
  acquisition_dates <- c()
  mass_spectrometers <- c()
  lc_ids <- c()
  column_ids <- c()
  column_type_lengths <- c()
  techniques <- c()
  experiment_ids <- c()
  cell_types <- c()
  gradient_lengths <- c()
  well_positions <- c()

  for (colname in quant_cols) {
    meta_data <- get_meta_data_from_name(colname)
    raw_file_names <- append(
      raw_file_names,
      meta_data$raw_file_name
    )
    acquisition_dates <- append(
      acquisition_dates,
      meta_data$acquisition_date
    )
    mass_spectrometers <- append(
      mass_spectrometers,
      meta_data$mass_spectrometer
    )
    lc_ids <- append(
      lc_ids,
      meta_data$lc_id
    )
    column_ids <- append(
      column_ids,
      meta_data$column_id
    )
    column_type_lengths <- append(
      column_type_lengths,
      meta_data$column_type_length
    )
    techniques <- append(
      techniques,
      meta_data$technique
    )
    experiment_ids <- append(
      experiment_ids,
      meta_data$experiment_id
    )
    cell_types <- append(
      cell_types,
      meta_data$cell_type
    )
    gradient_lengths <- append(
      gradient_lengths,
      meta_data$gradient_length
    )
    well_positions <- append(
      well_positions,
      meta_data$well_position
    )
  }

  df <- data.frame(
    quantCols = quant_cols,
    raw_file_name = raw_file_names,
    acquisition_date = acquisition_dates,
    mass_spectrometer = mass_spectrometers,
    lc_id = lc_ids,
    column_id = column_ids,
    column_type_length = column_type_lengths,
    technique = techniques,
    experiment_id = experiment_ids,
    cell_type = cell_types,
    gradient_length = gradient_lengths,
    well_position = well_positions
  )

  if (length(unique(df[, "raw_file_name"])) != length(df[, "raw_file_name"])) {
    stop(
      "Found non-unique RAW file/sample name. Can't create valid column data!",
      call. = FALSE
    )
  }
  base::rownames(df) <- df[, "raw_file_name"]

  df
}

#' Extracts meta data from a column/RAW file name based on the naming convention
#' of the Proteomics Tech Hub/Institute of Molecular Pathology.
#' Specific to the hPSC TE experiments.
#'
#' @param col_name The column/RAW file name (type: string).
#' @returns The meta data (type: list).
#' @examples
#' source("lib/util.R")
#' col_name <- "[1] 20231123_DIA_240k_20Th_40ms_FAIMSCV-48_gas3p8_SC_hPSC_D2.raw.PEP.Quantity"
#' (meta_data <- get_meta_data_from_name_hPSC_TE(col_name))
#' # $raw_file_name
#' # [1] "20231123_DIA_240k_20Th_40ms_FAIMSCV-48_gas3p8_SC_hPSC_D2.raw"
#' # $acquisition_date
#' # [1] "2023-11-23"
#' # $acquisition_method
#' # [1] "DIA"
#' # $resolution
#' # [1] "240k"
#' # $isolation_window
#' # [1] "20TH"
#' # $injection_time
#' # [1] "40ms"
#' # $faims_cv
#' # [1] "FAIMSCV-48"
#' # $cell_type
#' # [1] "hPSC"
#' # $well_position
#' # [1] "D2"
get_meta_data_from_name_hPSC_TE <- function(col_name) {
  id_file_str <- stringr::str_split_1(col_name, "[:space:]")
  if (length(id_file_str) != 2) {
    stop("Failed to parse column ID and column name!", call. = FALSE)
  }

  file_str <- id_file_str[2]
  file_stem_extension <- stringr::str_split_1(file_str, ".raw")
  if (length(file_stem_extension) != 2) {
    stop("Failed to parse file name and extension!", call. = FALSE)
  }

  file_stem <- file_stem_extension[1]
  meta_data <- stringr::str_split_1(file_stem, "_")
  if (length(meta_data) != 10) {
    stop("Failed to parse meta data from file name!", call. = FALSE)
  }

  annotated_meta_data <- list(
    raw_file_name = as.character(glue("{file_stem}.raw")),
    acquisition_date = lubridate::ymd(meta_data[1]),
    acquisition_method = meta_data[2],
    resolution = meta_data[3],
    isolation_window = meta_data[4],
    injection_time = meta_data[5],
    faims_cv = meta_data[6],
    cell_type = meta_data[9],
    well_position = meta_data[10]
  )

  annotated_meta_data
}

#' Extracts the column data from a Spectronaut result table
#' Specific to the hPSC TE experiments.
#'
#' @param data The Spectronaut result table (type: tibble).
#' @param pattern The regex pattern used to find the quantification columns
#'   (type: string).
#'   Used to extract meta data and build the column data.
#' @returns The Spectronaut column data (type: data.frame).
#' @examples
#' source("lib/util.R")
#' data <- read_data_single("data/PXD064564/JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz")
#' col_data <- get_col_data_table_hPSC_TE(data)
#' dim(col_data)
#' # [1] 33  9
get_col_data_table_hPSC_TE <- function(data, pattern = "\\.Quantity") {
  if (!is_tibble(data)) {
    stop("Parameter 'data' needs to be a tibble!", call. = FALSE)
  }
  quant_cols <- get_quant_cols(data, pattern)

  raw_file_names <- c()
  acquisition_dates <- c()
  acquisition_methods <- c()
  resolutions <- c()
  isolation_windows <- c()
  injection_times <- c()
  faims_cvs <- c()
  cell_types <- c()
  well_positions <- c()

  for (colname in quant_cols) {
    meta_data <- get_meta_data_from_name_hPSC_TE(colname)
    raw_file_names <- append(
      raw_file_names,
      meta_data$raw_file_name
    )
    acquisition_dates <- append(
      acquisition_dates,
      meta_data$acquisition_date
    )
    acquisition_methods <- append(
      acquisition_methods,
      meta_data$acquisition_method
    )
    resolutions <- append(
      resolutions,
      meta_data$resolution
    )
    isolation_windows <- append(
      isolation_windows,
      meta_data$isolation_window
    )
    injection_times <- append(
      injection_times,
      meta_data$injection_time
    )
    faims_cvs <- append(
      faims_cvs,
      meta_data$faims_cv
    )
    cell_types <- append(
      cell_types,
      meta_data$cell_type
    )
    well_positions <- append(
      well_positions,
      meta_data$well_position
    )
  }

  df <- data.frame(
    quantCols = quant_cols,
    raw_file_name = raw_file_names,
    acquisition_date = acquisition_dates,
    acquisition_method = acquisition_methods,
    resolution = resolutions,
    isolation_window = isolation_windows,
    injection_time = injection_times,
    faims_cv = faims_cvs,
    cell_type = cell_types,
    well_position = well_positions
  )

  if (length(unique(df[, "raw_file_name"])) != length(df[, "raw_file_name"])) {
    stop(
      "Found non-unique RAW file/sample name. Can't create valid column data!",
      call. = FALSE
    )
  }
  base::rownames(df) <- df[, "raw_file_name"]

  df
}

#' Extracts the row data from a Spectronaut result table
#'
#' @param data The Spectronaut result table (type: tibble).
#' @param row_data_cols Which columns should be selected as row data from the
#'   Spectronaut result table (type: vector of strings).
#' @param rownames_col The column that should be used as rownames of the
#'   row data `data.frame` (type: string).
#'   Defaults to `NULL` (a numeric index is used).
#' @returns The Spectronaut row data (type: data.frame).
#' @examples
#' source("lib/util.R")
#' data <- read_data_single("data/PXD064564/JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz")
#' row_data <- get_row_data_table(
#'   data,
#'   c(
#'     "PG.ProteinGroups",
#'     "PG.Genes",
#'     "PG.CV",
#'     "PG.AvgLog2Quantity",
#'     "PG.Pvalue",
#'     "PG.Qvalue",
#'     "PG.PEP",
#'     "PG.Cscore"
#'   ),
#'   rownames_col = "PG.ProteinGroups"
#' )
#' dim(row_data)
#' # [1] 3456    8
get_row_data_table <- function(data, row_data_cols, rownames_col = NULL) {
  if (!is_tibble(data)) {
    stop("Parameter 'data' needs to be a tibble!", call. = FALSE)
  }

  df <- base::as.data.frame(data[, row_data_cols])

  if (is.null(rownames_col)) {
    base::rownames(df) <- seq_len(nrow(data))
  } else {
    if (nrow(unique(data[, rownames_col])) != nrow(data[, rownames_col])) {
      stop("Rownames column contains non-unique entries", call. = FALSE)
    }
    base::rownames(df) <- dplyr::pull(data, rownames_col)
  }

  df
}

#' Reads Spectronaut result files from a directory
#'
#' @param dir_path Path to the directory to read from (type: string).
#' @param show_problems Show problems while reading files (type: boolean).
#'   Defaults to `TRUE`.
#' @returns List containing `data` (list of tibbles) and `data_problems`
#'   (tibble) containing a summary of problems that occured during reading (if
#'   any) (type: list).
#' @examples
#' source("lib/util.R")
#' data_and_problems <- read_data_from_dir("data/PXD049412/", show_problems = FALSE)
#' length(data_and_problems$data)
#' # [1] 14
read_data_from_dir <- function(dir_path, show_problems = TRUE) {
  data <- list()
  data_problems <- tibble()
  xz_files <- list.files(dir_path, pattern = "*.xz", full.names = TRUE)
  for (xz_file in xz_files) {
    curr_index <- length(data) + 1
    data[[curr_index]] <- readr::read_tsv(xz_file, na = NAN_CHARACTERS)
    data_problems <- rbind(data_problems, problems(data[[curr_index]]))
    if (show_problems && nrow(problems(data[[curr_index]])) > 0) {
      show(problems(data[[curr_index]]))
    }
  }
  list(data = data, data_problems = data_problems)
}

#' Reads a single Spectronaut result file
#'
#' @param file_path Path to the Spectronaut result file (type: string).
#' @returns The Spectronaut result as a tibble (type: tibble).
#' @examples
#' source("lib/util.R")
#' data <- read_data_single("data/PXD064564/JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz")
#' dim(data)
#' # [1] 3456  173
read_data_single <- function(file_path) {
  readr::read_tsv(file_path, na = NAN_CHARACTERS)
}

#' Parses the stripped peptide sequence from the precursor id
#'
#' @param precursor_seq The precursor sequence/id (type: string).
#' @returns The stripped peptide sequence (type: string).
#' @examples
#' source("lib/util.R")
#' precursor <- "_SHM[Oxidation (M)]SGSPGPGGSNTAPSTPVIGGSDKPGM[Oxidation (M)]EEK_.4"
#' peptide <- "SHMSGSPGPGGSNTAPSTPVIGGSDKPGMEEK"
#' peptide_seq(precursor)
#' # [1] "SHMSGSPGPGGSNTAPSTPVIGGSDKPGMEEK"
#' peptide_seq(precursor) == peptide
#' # [1] TRUE
#' precursor <- "_[Acetyl (Protein N-term)]AGQHLPVPR_.2"
#' peptide <- "AGQHLPVPR"
#' peptide_seq(precursor) == peptide
#' # [1] TRUE
peptide_seq <- function(precursor_seq) {
  peptide <- gsub("\\[.*?\\]", "", precursor_seq, perl = TRUE)
  peptide <- sub("\\.[0-9]+$", "", peptide)
  peptide <- gsub("^_+|_+$", "", peptide)
  peptide
}

#' Adds median intensity per cell/column to the column data
#'
#' @param quant_data The quant data matrix (type: matrix).
#' @param col_data The column data data frame (type: data.frame)
#' @returns The column data with annotated median intensity (type: data.frame).
#' @examples
#' source("lib/util.R")
#' data <- read_data_single("data/PXD064564/JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz")
#' proteins_table <- data |> dplyr::filter(!grepl("cont_", PG.ProteinGroups))
#' proteins_quant_cols <- get_quant_cols(proteins_table)
#' proteins_quant_data <- get_quant_data_table(
#'   proteins_table,
#'   rownames_col = "PG.ProteinGroups"
#' )
#' proteins_col_data <- get_col_data_table_hPSC_TE(proteins_table) |>
#'   add_log_median_intensity(proteins_quant_data, col_data = _)
#' colnames(proteins_col_data)
#' # [1] "quantCols"          "raw_file_name"      "acquisition_date"   "acquisition_method" "resolution"
#' # [6] "isolation_window"   "injection_time"     "faims_cv"           "cell_type"          "well_position"
#' # [11] "median_intensity"
add_log_median_intensity <- function(quant_data, col_data) {
  if (!is.matrix(quant_data)) {
    stop("Quant data needs to be a matrix!", call. = FALSE)
  }
  if (!is.data.frame(col_data)) {
    stop("Column data needs to be a data frame!", call. = FALSE)
  }

  quant_zero_na <- replace(quant_data, which(quant_data == 0.0), NA)
  quant_log <- log2(quant_zero_na)
  col_medians <- colMedians(quant_log, na.rm = TRUE)
  if (!all(names(col_medians) == rownames(col_data))) {
    stop(
      "Column names of quant data does not match row names of column data!",
      call. = FALSE
    )
  }

  col_data["median_intensity"] <- col_medians
  col_data
}
