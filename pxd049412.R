library(tidyverse)
library(glue)
library(scp)

# constants
NAN_CHARACTERS <- c("", "NA", "NAN", "NULL", "None", "Unknown", "Filtered")

# helper functions
get_raw_file_name <- function(col_name) {
  id_file_str <- stringr::str_split_1(col_name, "[:space:]")
  if (length(id_file_str) != 2) {
    stop("Failed to parse column ID and column name!", .call = FALSE)
  }
  file_str <- id_file_str[2]
  file_stem_extension <- stringr::str_split_1(file_str, ".raw")
  if (length(file_stem_extension) != 2) {
    stop("Failed to parse file name and extension!", .call = FALSE)
  }
  file_stem <- file_stem_extension[1]
  glue("{file_stem}.raw")
}

get_quant_data_table <- function(data, pattern = "\\.Quantity") {
  quant_cols <- colnames(data)[grep(pattern, colnames(data))]
  raw_file_names <- c()
  for (quant_col in quant_cols) {
    raw_file_names <- append(raw_file_names, get_raw_file_name(quant_col))
  }

  quant_data <- as.matrix(data[, quant_cols])
  base::rownames(quant_data) <- data$EG.PrecursorId
  base::colnames(quant_data) <- raw_file_names
  quant_data
}


get_meta_data_from_name <- function(col_name) {
  id_file_str <- stringr::str_split_1(col_name, "[:space:]")
  if (length(id_file_str) != 2) {
    stop("Failed to parse column ID and column name!", .call = FALSE)
  }
  file_str <- id_file_str[2]
  file_stem_extension <- stringr::str_split_1(file_str, ".raw")
  if (length(file_stem_extension) != 2) {
    stop("Failed to parse file name and extension!", .call = FALSE)
  }
  file_stem <- file_stem_extension[1]
  meta_data <- stringr::str_split_1(file_stem, "_")
  if (length(meta_data) != 10) {
    stop("Failed to parse meta data from file name!", .call = FALSE)
  }
  annotated_meta_data <- list(
    raw_file_name = glue("{file_stem}.raw"),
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
}

get_col_data_table <- function(data, pattern = "\\.Quantity") {
  quant_cols <- colnames(data)[grep(pattern, colnames(data))]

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
    raw_file_names <- c(raw_file_names, meta_data$raw_file_name)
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
  base::rownames(df) <- df$raw_file_name
  df
}

# read files
data <- list()
xz_files <- list.files("data/PXD049412/", pattern = "*.xz", full.names = TRUE)
for (xz_file in xz_files) {
  curr_index <- length(data) + 1
  data[[curr_index]] <- readr::read_tsv(xz_file, na = NAN_CHARACTERS)
  if (nrow(problems(data[[curr_index]])) > 0) {
    show(problems(data[[curr_index]]))
  }
}

# debug - if we don't use "Filtered" as an NA value, this will create problems
problems(data[[9]])

d1 <- data[[1]]
colnames(d1)
# PG.ProteinGroups
# PEP.IsProteinGroupSpecific
# PEP.IsGeneSpecific
# EG.PrecursorId
# [{id}] {RAW}.PEP.Quantity
# [{id}] {RAW}.PEP.MS1Quantity
# [{id}] {RAW}.PEP.MS2Quantity
# [{id}] {RAW}.PEP.MS1ChannelQuantities
# [{id}] {RAW}.EG.MeanApexRT
# [{id}] {RAW}.EG.ApexRT

quant_data <- get_quant_data_table(d1)
col_data <- get_col_data_table(d1)
