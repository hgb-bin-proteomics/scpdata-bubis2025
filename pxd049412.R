#!/usr/bin/env Rscript

library(tidyverse)
library(glue)
library(scp)

set.seed(0)

source("lib/util.R")

data_and_problems <- read_data_from_dir(
  "data/PXD049412/",
  show_problems = FALSE
)

# debug - if we don't use "Filtered" as an NA value, this will create problems
data_and_problems$data_problems

# --------------------------------- dataset 1 ----------------------------------

d1 <- data_and_problems$data[[1]]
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

# jarl-ignore-start unused_object: example
d1_quant_data <- get_quant_data_table(
  d1,
  pattern = "\\.Quantity",
  rownames_col = "EG.PrecursorId"
)
d1_col_data <- get_col_data_table(
  d1,
  pattern = "\\.Quantity"
)
d1_row_data <- get_row_data_table(
  d1,
  row_data_cols = c(
    "PG.ProteinGroups",
    "PEP.IsProteinGroupSpecific",
    "PEP.IsGeneSpecific",
    "EG.PrecursorId"
  ),
  rownames_col = "EG.PrecursorId"
)
# jarl-ignore-end unused_object
