#!/usr/bin/env Rscript

library(tidyverse)
library(glue)
library(scp)

source("lib/util.R")

# ---------- TE + hPSC ----------

# files
base_path <- as_glue("data/PXD064564/")
# f1 <- "JB_hPSC_TE_100SC_240k_20Th_40ms_50SPD_MBR_Report_Peptides_JB_Pivot.tsv.xz"
# f2 <- "JB_hPSC_TE_100SC_240k_20Th_40ms_50SPD_MBR_Report_Protein_JB_Pivot.tsv.xz"
# f3 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_MBR_Report_Peptides_JB_Pivot.tsv.xz"
# f4 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_MBR_Report_Protein_JB_Pivot.tsv.xz"
# f5 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_noMBR_Report_Peptides_JB_Pivot.tsv.xz"
# f6 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz"
f7 <- "JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Peptides_JB_Pivot.tsv.xz"
f8 <- "JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz"

# 6 wells with 100 cells
# df1 <- read_data_single(base_path + f1)
# colnames(df1)
# df2 <- read_data_single(base_path + f2)
# colnames(df2)

# 4 blanks
# df3 <- read_data_single(base_path + f3)
# colnames(df3)
# df4 <- read_data_single(base_path + f4)
# colnames(df4)
# df5 <- read_data_single(base_path + f5)
# colnames(df5)
# df6 <- read_data_single(base_path + f6)
# colnames(df6)

# 33 single cells
df7 <- read_data_single(base_path + f7)
colnames(df7)

df8 <- read_data_single(base_path + f8)
colnames(df8)
