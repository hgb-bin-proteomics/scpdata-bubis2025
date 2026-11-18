#!/usr/bin/env Rscript

library(tidyverse)
library(glue)
library(scp)

source("lib/util.R")

# ---------- TE + hPSC ----------

# files
base_path <- as_glue("data/PXD064564/")
f1 <- "JB_hPSC_TE_100SC_240k_20Th_40ms_50SPD_MBR_Report_Peptides_JB_Pivot.tsv.xz"
f2 <- "JB_hPSC_TE_100SC_240k_20Th_40ms_50SPD_MBR_Report_Protein_JB_Pivot.tsv.xz"
f3 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_MBR_Report_Peptides_JB_Pivot.tsv.xz"
f4 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_MBR_Report_Protein_JB_Pivot.tsv.xz"
f5 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_noMBR_Report_Peptides_JB_Pivot.tsv.xz"
f6 <- "JB_hPSC_TE_blanks_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz"
f7 <- "JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Peptides_JB_Pivot.tsv.xz"
f8 <- "JB_hPSC_TE_SC_240k_20Th_40ms_50SPD_noMBR_Report_Protein_JB_Pivot.tsv.xz"

df1 <- read_data_single(base_path + f1)
