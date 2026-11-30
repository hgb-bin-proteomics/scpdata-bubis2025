#!/usr/bin/env Rscript

library(tidyverse)
library(glue)
library(scp)
library(SingleCellExperiment)
library(patchwork)
library(scater)
library(ggsci)

set.seed(0)

source("lib/util.R")

# --------------------------------- TE + hPSC ----------------------------------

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

# peptides

peptides_table <- df7 |>
  dplyr::mutate(PEP.PeptideSequence = peptide_seq(EG.PrecursorId)) |>
  dplyr::distinct(PEP.PeptideSequence, .keep_all = TRUE)
peptides_quant_cols <- get_quant_cols(peptides_table)
peptides_quant_data <- get_quant_data_table(
  peptides_table,
  rownames_col = "PEP.PeptideSequence"
)
peptides_col_data <- get_col_data_table_hPSC_TE(peptides_table) |>
  add_log_median_intensity(peptides_quant_data, col_data = _)
peptides_row_data <- get_row_data_table(
  peptides_table,
  c(
    "PEP.IsProteinGroupSpecific",
    "PEP.IsGeneSpecific",
    "EG.PrecursorId",
    "PEP.PeptideSequence"
  ),
  rownames_col = "PEP.PeptideSequence"
)

bubis2025_peptides <- scp::readSCP(
  assayData = peptides_table,
  quantCols = peptides_quant_cols,
  colData = peptides_col_data,
  name = "peptides",
  fnames = "PEP.PeptideSequence"
)
bubis2025_peptides <- zeroIsNA(
  bubis2025_peptides,
  i = names(bubis2025_peptides)
)
bubis2025_peptides <- logTransform(
  bubis2025_peptides,
  i = "peptides",
  name = "peptides_log"
)
plot(bubis2025_peptides)

# check peptides

assay(bubis2025_peptides, 1)
dim(assay(bubis2025_peptides, 1))
colData(bubis2025_peptides)
rowData(bubis2025_peptides)[["peptides"]]

# proteins

proteins_table <- df8 |> dplyr::filter(!grepl("cont_", PG.ProteinGroups))
proteins_quant_cols <- get_quant_cols(proteins_table)
proteins_quant_data <- get_quant_data_table(
  proteins_table,
  rownames_col = "PG.ProteinGroups"
)
proteins_col_data <- get_col_data_table_hPSC_TE(proteins_table) |>
  add_log_median_intensity(proteins_quant_data, col_data = _)
proteins_row_data <- get_row_data_table(
  proteins_table,
  c(
    "PG.ProteinGroups",
    "PG.Genes",
    "PG.CV",
    "PG.AvgLog2Quantity",
    "PG.Pvalue",
    "PG.Qvalue",
    "PG.PEP",
    "PG.Cscore"
  ),
  rownames_col = "PG.ProteinGroups"
)

bubis2025_proteins <- scp::readSCP(
  assayData = proteins_table,
  quantCols = proteins_quant_cols,
  colData = proteins_col_data,
  name = "proteins",
  fnames = "PG.ProteinGroups"
)
bubis2025_proteins <- zeroIsNA(
  bubis2025_proteins,
  i = names(bubis2025_proteins)
)
bubis2025_proteins <- logTransform(
  bubis2025_proteins,
  i = "proteins",
  name = "proteins_log"
)
plot(bubis2025_proteins)

# check proteins

assay(bubis2025_proteins, 1)
dim(assay(bubis2025_proteins, 1))
colData(bubis2025_proteins)
rowData(bubis2025_proteins)[["proteins"]]

# scplainer peptides

(sce <- getWithColData(bubis2025_peptides, "peptides_log"))

hist(sce$median_intensity, breaks = 10)

f <- ~ 1 + median_intensity + cell_type
sce <- scpModelWorkflow(sce, formula = f)
scpModelFilterThreshold(sce) <- 3
scpModelFilterPlot(sce)

(vaRes <- scpVarianceAnalysis(sce))
scpVariancePlot(vaRes)

scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "cell_type",
  decreasing = TRUE,
  combined = FALSE
) +
  scpVariancePlot(
    vaRes,
    top = 10,
    by = "percentExplainedVar",
    effect = "median_intensity",
    decreasing = TRUE,
    combined = FALSE
  ) +
  plot_layout(ncol = 1, guides = "collect")

(daRes <- scpDifferentialAnalysis(
  sce,
  contrasts = list(c(
    "cell_type",
    names(table(sce$cell_type))[1],
    names(table(sce$cell_type))[2]
  ))
))

np <- scpModelFilterNPRatio(sce)
daRes <- scpAnnotateResults(
  daRes,
  data.frame(feature = names(np), np_ratio = np),
  by = "feature"
)

scpVolcanoPlot(
  daRes,
  top = 10,
  pointParams = list(aes(colour = np_ratio), size = 1.5, shape = 2)
)

(caRes <- scpComponentAnalysis(
  sce,
  ncomp = 20,
  method = "APCA",
  effect = "cell_type"
))
(caResCells <- caRes$bySample)
caResCells <- scpAnnotateResults(
  caResCells,
  colData(sce),
  by = "cell",
  by2 = "quantCols"
)
scpComponentPlot(
  caResCells,
  pointParams = list(aes(colour = cell_type))
) |>
  wrap_plots(ncol = 1, guides = "collect")

sce <- addReducedDims(sce, caResCells)
sce <- runTSNE(sce, dimred = "APCA_cell_type")
plotTSNE(sce, colour_by = "cell_type", point_alpha = 1.0, point_size = 3) +
  ggtitle("t-SNE on 20 APCA components: TE vs. hPSC") +
  scale_color_discrete(name = "Cell Type", palette = ggsci::pal_npg()) +
  theme_minimal(base_size = 15)

# scplainer proteins

(sce <- getWithColData(bubis2025_proteins, "proteins_log"))

hist(sce$median_intensity, breaks = 10)

f <- ~ 1 + median_intensity + cell_type
sce <- scpModelWorkflow(sce, formula = f)
scpModelFilterThreshold(sce) <- 3
scpModelFilterPlot(sce)

(vaRes <- scpVarianceAnalysis(sce))
scpVariancePlot(vaRes)

scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "cell_type",
  decreasing = TRUE,
  combined = FALSE
) +
  scpVariancePlot(
    vaRes,
    top = 10,
    by = "percentExplainedVar",
    effect = "median_intensity",
    decreasing = TRUE,
    combined = FALSE
  ) +
  plot_layout(ncol = 1, guides = "collect")

(daRes <- scpDifferentialAnalysis(
  sce,
  contrasts = list(c(
    "cell_type",
    names(table(sce$cell_type))[1],
    names(table(sce$cell_type))[2]
  ))
))

np <- scpModelFilterNPRatio(sce)
daRes <- scpAnnotateResults(
  daRes,
  rowData(sce),
  by = "feature",
  by2 = "PG.ProteinGroups"
)
daRes <- scpAnnotateResults(
  daRes,
  data.frame(feature = names(np), np_ratio = np),
  by = "feature"
)

scpVolcanoPlot(
  daRes,
  top = 10,
  textBy = "PG.Genes",
  pointParams = list(aes(colour = np_ratio), size = 1.5, shape = 2)
)

(caRes <- scpComponentAnalysis(
  sce,
  ncomp = 20,
  method = "APCA",
  effect = "cell_type"
))
(caResCells <- caRes$bySample)
caResCells <- scpAnnotateResults(
  caResCells,
  colData(sce),
  by = "cell",
  by2 = "quantCols"
)
scpComponentPlot(
  caResCells,
  pointParams = list(aes(colour = cell_type))
) |>
  wrap_plots(ncol = 1, guides = "collect")

sce <- addReducedDims(sce, caResCells)
sce <- runTSNE(sce, dimred = "APCA_cell_type")
plotTSNE(sce, colour_by = "cell_type", point_alpha = 1.0, point_size = 3) +
  ggtitle("t-SNE on 20 APCA components: TE vs. hPSC") +
  scale_color_discrete(name = "Cell Type", palette = ggsci::pal_npg()) +
  theme_minimal(base_size = 15)
