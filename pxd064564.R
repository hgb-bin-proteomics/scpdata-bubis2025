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

## quant data
peptides_table <- df7 |>
  dplyr::mutate(PEP.PeptideSequence = peptide_seq(EG.PrecursorId)) |>
  dplyr::distinct(PEP.PeptideSequence, .keep_all = TRUE)
peptides_quant_cols <- get_quant_cols(peptides_table)
peptides_quant_data <- get_quant_data_table(
  peptides_table,
  rownames_col = "PEP.PeptideSequence"
)

## col data
peptides_col_data <- get_col_data_table_hPSC_TE(peptides_table) |>
  add_log_median_intensity(peptides_quant_data, col_data = _)

## row data
# jarl-ignore-start unused_object: documentation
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
# jarl-ignore-end unused_object

## QFeatures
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
validObject(bubis2025_peptides)

# save peptides

readr::write_rds(
  bubis2025_peptides,
  "qfeatures/bubis2025_peptides.rds",
  compress = "xz",
  compression = 9L
)
tmp <- readr::read_rds("qfeatures/bubis2025_peptides.rds")
identical(bubis2025_peptides, tmp)

# proteins

## quant data
proteins_table <- df8 |>
  dplyr::filter(!grepl("cont_", PG.ProteinGroups, fixed = TRUE))
proteins_quant_cols <- get_quant_cols(proteins_table)
proteins_quant_data <- get_quant_data_table(
  proteins_table,
  rownames_col = "PG.ProteinGroups"
)

## col data
proteins_col_data <- get_col_data_table_hPSC_TE(proteins_table) |>
  add_log_median_intensity(proteins_quant_data, col_data = _)

## row data
# jarl-ignore-start unused_object: documentation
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
# jarl-ignore-end unused_object

## QFeatures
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
validObject(bubis2025_proteins)

# save proteins

readr::write_rds(
  bubis2025_proteins,
  "qfeatures/bubis2025_proteins.rds",
  compress = "xz",
  compression = 9L
)
tmp <- readr::read_rds("qfeatures/bubis2025_proteins.rds")
identical(bubis2025_proteins, tmp)

# scplainer peptides

(sce <- getWithColData(bubis2025_peptides, "peptides_log"))

hist(sce$median_intensity, breaks = 10)

f <- ~ 1 + median_intensity + cell_type
sce <- scpModelWorkflow(sce, formula = f)
scpModelFilterThreshold(sce) <- 3
scpModelFilterPlot(sce) +
  theme_minimal(base_size = 15)

(vaRes <- scpVarianceAnalysis(sce))
scpVariancePlot(vaRes) +
  ggtitle("Total Explained Variance") +
  theme_minimal(base_size = 15)

scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "cell_type",
  decreasing = TRUE,
  combined = FALSE
) +
  ggtitle("Top 10 Peptides by Explained Variance (Cell Type)") +
  theme_minimal(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "median_intensity",
  decreasing = TRUE,
  combined = FALSE
) +
  ggtitle("Top 10 Peptides by Explained Variance (Median Intensity)") +
  theme_minimal(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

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
)[[1]] +
  ggtitle("Differential Abundance: TE vs. hPSC") +
  scale_color_tw3(name = "NP Ratio", palette = "blue", alpha = 0.8) +
  theme_minimal(base_size = 15)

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

p <- scpComponentPlot(
  caResCells,
  pointParams = list(aes(colour = cell_type))
)
p[[1]] <- p[[1]] +
  ggtitle("APCA on Unmodelled Data") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p[[2]] <- p[[2]] +
  ggtitle("APCA on Residuals") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p[[3]] <- p[[3]] +
  ggtitle("APCA on Cell Type") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p |>
  wrap_plots(ncol = 1, guides = "collect")

sce <- addReducedDims(sce, caResCells)
sce <- scater::runTSNE(sce, dimred = "APCA_cell_type")
scater::plotTSNE(
  sce,
  colour_by = "cell_type",
  point_alpha = 0.8,
  point_size = 3
) +
  ggtitle("t-SNE on 20 APCA components: TE vs. hPSC") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)

# scplainer proteins

(sce <- getWithColData(bubis2025_proteins, "proteins_log"))

hist(sce$median_intensity, breaks = 10)

f <- ~ 1 + median_intensity + cell_type
sce <- scpModelWorkflow(sce, formula = f)
scpModelFilterThreshold(sce) <- 3
scpModelFilterPlot(sce) +
  theme_minimal(base_size = 15)

(vaRes <- scpVarianceAnalysis(sce))
scpVariancePlot(vaRes) +
  ggtitle("Total Explained Variance") +
  theme_minimal(base_size = 15)

scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "cell_type",
  decreasing = TRUE,
  combined = FALSE
) +
  ggtitle("Top 10 Proteins by Explained Variance (Cell Type)") +
  theme_minimal(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "median_intensity",
  decreasing = TRUE,
  combined = FALSE
) +
  ggtitle("Top 10 Proteins by Explained Variance (Median Intensity)") +
  theme_minimal(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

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
)[[1]] +
  ggtitle("Differential Abundance: TE vs. hPSC") +
  scale_color_tw3(name = "NP Ratio", palette = "blue", alpha = 0.8) +
  theme_minimal(base_size = 15)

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

p <- scpComponentPlot(
  caResCells,
  pointParams = list(aes(colour = cell_type))
)
p[[1]] <- p[[1]] +
  ggtitle("APCA on Unmodelled Data") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p[[2]] <- p[[2]] +
  ggtitle("APCA on Residuals") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p[[3]] <- p[[3]] +
  ggtitle("APCA on Cell Type") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p |>
  wrap_plots(ncol = 1, guides = "collect")

sce <- addReducedDims(sce, caResCells)
sce <- scater::runTSNE(sce, dimred = "APCA_cell_type")
scater::plotTSNE(
  sce,
  colour_by = "cell_type",
  point_alpha = 0.8,
  point_size = 3
) +
  ggtitle("t-SNE on 20 APCA components: TE vs. hPSC") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)

# -------------------------- TE + hPSC (Figure 5b,c) ---------------------------

# files
base_path <- as_glue("data/PXD064564/")
f9 <- "JB_TE_SC_240k_20Th_40ms_50SPD_MBR_Report_Protein_JB_Pivot.tsv.xz"
f10 <- "JB_hPSC_SC_240k_20Th_40ms_50SPD_MBR_Report_Protein_JB_Pivot.tsv.xz"

df9 <- read_data_single(base_path + f9)
colnames(df9)

df10 <- read_data_single(base_path + f10)
colnames(df10)

fig5_data <- dplyr::full_join(
  df9,
  df10,
  by = "PG.ProteinGroups",
  suffix = c(".TE", ".hPSC")
)
dim(fig5_data)
# [1] 3073  180 # -> matches numbers from publication

fig5_data <- fig5_data |>
  mutate(
    PG.Genes = ifelse(is.na(PG.Genes.TE), PG.Genes.hPSC, PG.Genes.TE)
  )

# remove any PG with less than 5 observed values as proposed by authors
# equivalent to `pandas.DataFrame.dropna(thresh=5)`
# see: https://github.com/SimpleNumber/SCP_on_AstralMS/blob/main/Figure_5.ipynb
fig5_data <- fig5_data |>
  dplyr::filter(
    rowSums(
      !is.na(
        dplyr::pick(
          tidyselect::all_of(
            get_quant_cols(fig5_data)
          )
        )
      )
    ) >=
      5
  )
dim(fig5_data)
# [1] 2787  181 # -> matches numbers from publication

# proteins

## quant data
# fig5_data <- fig5_data |> dplyr::filter(!grepl("cont_", PG.ProteinGroups))
fig5_quant_cols <- get_quant_cols(fig5_data)
fig5_quant_data <- get_quant_data_table(
  fig5_data,
  rownames_col = "PG.ProteinGroups"
)

## col data
fig5_col_data <- get_col_data_table_hPSC_TE(fig5_data) |>
  add_log_median_intensity(fig5_quant_data, col_data = _)

## row data
# jarl-ignore-start unused_object: documentation
fig5_row_data <- get_row_data_table(
  fig5_data,
  c(
    "PG.ProteinGroups",
    "PG.Genes",
    "PG.Genes.TE",
    "PG.CV.TE",
    "PG.AvgLog2Quantity.TE",
    "PG.Pvalue.TE",
    "PG.Qvalue.TE",
    "PG.PEP.TE",
    "PG.Cscore.TE",
    "PG.Genes.hPSC",
    "PG.CV.hPSC",
    "PG.AvgLog2Quantity.hPSC",
    "PG.Pvalue.hPSC",
    "PG.Qvalue.hPSC",
    "PG.PEP.hPSC",
    "PG.Cscore.hPSC"
  ),
  rownames_col = "PG.ProteinGroups"
)
# jarl-ignore-end unused_object

## confirm same cells as noMBR
length(intersect(
  fig5_col_data$raw_file_name,
  proteins_col_data$raw_file_name
)) ==
  33

## QFeatures
bubis2025_fig5_data <- scp::readSCP(
  assayData = fig5_data,
  quantCols = fig5_quant_cols,
  colData = fig5_col_data,
  name = "proteins",
  fnames = "PG.ProteinGroups"
)
bubis2025_fig5_data <- zeroIsNA(
  bubis2025_fig5_data,
  i = names(bubis2025_fig5_data)
)
bubis2025_fig5_data <- logTransform(
  bubis2025_fig5_data,
  i = "proteins",
  name = "proteins_log"
)
# normalize as proposed by authors
# see: https://github.com/SimpleNumber/SCP_on_AstralMS/blob/main/Figure_5.ipynb
sce <- getWithColData(bubis2025_fig5_data, "proteins_log")
scaled <- scale(assay(sce))
assay(sce) <- scaled
bubis2025_fig5_data <- addAssay(
  bubis2025_fig5_data,
  sce,
  name = "proteins_norm"
)
bubis2025_fig5_data <- addAssayLinkOneToOne(
  bubis2025_fig5_data,
  from = "proteins_log",
  to = "proteins_norm"
)
# impute as proposed by authors
# see: https://github.com/SimpleNumber/SCP_on_AstralMS/blob/main/Figure_5.ipynb
bubis2025_fig5_data <- QFeatures::impute(
  bubis2025_fig5_data,
  i = "proteins_norm",
  name = "proteins_imputed",
  method = "min"
)
plot(bubis2025_fig5_data)

# check proteins

assay(bubis2025_fig5_data, 1)
dim(assay(bubis2025_fig5_data, 1))
colData(bubis2025_fig5_data)
rowData(bubis2025_fig5_data)[["proteins"]]
validObject(bubis2025_fig5_data)

# save proteins

readr::write_rds(
  bubis2025_fig5_data,
  "qfeatures/bubis2025_fig5_data.rds",
  compress = "xz",
  compression = 9L
)
tmp <- readr::read_rds("qfeatures/bubis2025_fig5_data.rds")
identical(bubis2025_fig5_data, tmp)

# PCA

(sce <- as(bubis2025_fig5_data[["proteins_imputed"]], "SingleCellExperiment"))

sce <- scater::runPCA(
  sce,
  ncomponents = 3,
  ntop = Inf,
  scale = FALSE,
  exprs_values = 1,
  name = "PCA"
)
scater::plotReducedDim(
  sce,
  dimred = "PCA",
  color_by = "cell_type",
  point_size = 3,
  point_alpha = 1
) +
  ggtitle("PCA: TE vs. hPSC") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)

# UMAP

sce <- scater::runUMAP(
  sce,
  ncomponents = 2,
  n_neighbors = 15,
  ntop = Inf,
  scale = FALSE,
  exprs_values = 1,
  dimred = "PCA",
  name = "UMAP",
  seed = 0
)
scater::plotReducedDim(
  sce,
  dimred = "UMAP",
  color_by = "cell_type",
  point_size = 3,
  point_alpha = 1
) +
  ggtitle("UMAP: TE vs. hPSC") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)

# comparison to scplainer

(sce <- getWithColData(bubis2025_fig5_data, "proteins_log"))

hist(sce$median_intensity, breaks = 10)

f <- ~ 1 + median_intensity + cell_type
sce <- scpModelWorkflow(sce, formula = f)
scpModelFilterThreshold(sce) <- 3
scpModelFilterPlot(sce) +
  theme_minimal(base_size = 15)

(vaRes <- scpVarianceAnalysis(sce))
scpVariancePlot(vaRes) +
  ggtitle("Total Explained Variance") +
  theme_minimal(base_size = 15)

scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "cell_type",
  decreasing = TRUE,
  combined = FALSE
) +
  ggtitle("Top 10 Proteins by Explained Variance (Cell Type)") +
  theme_minimal(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
scpVariancePlot(
  vaRes,
  top = 10,
  by = "percentExplainedVar",
  effect = "median_intensity",
  decreasing = TRUE,
  combined = FALSE
) +
  ggtitle("Top 10 Proteins by Explained Variance (Median Intensity)") +
  theme_minimal(base_size = 15) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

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
)[[1]] +
  ggtitle("Differential Abundance: TE vs. hPSC") +
  scale_color_tw3(name = "NP Ratio", palette = "blue", alpha = 0.8) +
  theme_minimal(base_size = 15)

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

p <- scpComponentPlot(
  caResCells,
  pointParams = list(aes(colour = cell_type))
)
p[[1]] <- p[[1]] +
  ggtitle("APCA on Unmodelled Data") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p[[2]] <- p[[2]] +
  ggtitle("APCA on Residuals") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p[[3]] <- p[[3]] +
  ggtitle("APCA on Cell Type") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
p |>
  wrap_plots(ncol = 1, guides = "collect")

sce <- addReducedDims(sce, caResCells)
sce <- scater::runTSNE(sce, dimred = "APCA_cell_type")
scater::plotTSNE(
  sce,
  colour_by = "cell_type",
  point_alpha = 0.8,
  point_size = 3
) +
  ggtitle("t-SNE on 20 APCA components: TE vs. hPSC") +
  scale_color_discrete(
    name = "Cell Type",
    palette = ggsci::pal_npg(alpha = 0.8)
  ) +
  theme_minimal(base_size = 15)
