library(tidyverse)
library(glue)
library(scp)

# constants
NAN_CHARACTERS <- c("", "NA", "NAN", "NULL", "None", "Unknown")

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

# debug
problems(data[[9]])

dd <- data[[9]]

ddl <- dd[1833, ]
