# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
## scFlowGate on a Seurat object -------------------------------------------------
library(Seurat)
library(scFlowGate)
library(ggplot2)

# obj: a Seurat object with gene symbols as features, normalised (NormalizeData)
# and with a PCA (RunPCA). Counts work too: scFlowGate log-normalises them.
# obj <- readRDS("my_skin_tumour.rds")

fg_gate_tree()                                   # the hierarchy that will be applied

obj <- scFlowGate(obj, context = "skin_cancer",  # or "blood", "bone_marrow", "all"
                  reduction = "pca", k = 10)     # adds fg_* columns to meta.data
table(obj$fg_lineage)
DimPlot(obj, group.by = "fg_cell_type", label = TRUE, repel = TRUE) + NoLegend()

# Whole clusters + lineage-mismatch QC
obj <- scFlowGate(obj, context = "skin_cancer", clusters = "seurat_clusters")
DimPlot(obj, group.by = "fg_cluster_cell_type", label = TRUE, repel = TRUE) + NoLegend()
DimPlot(obj, group.by = "fg_qc_flag")                       # where the mismatches sit
res <- fg_gate(obj, context = "skin_cancer", clusters = "seurat_clusters")
res$clusters[res$clusters$qc_status == "REVIEW",
             c("cluster_cell_type", "lineage_composition", "qc_flags", "marker_mismatches")]
fg_qc_plot(res)

# Keep the full result for reports and plots
res <- fg_gate(obj, context = "skin_cancer")
fg_summary(res)                                  # population table, like a flow stats sheet
fg_marker_check(res, "Tumour-infiltrating Treg") # back-gating check: expected vs observed
fg_biaxial(res, "CD3E", "CD8A", parent = "T cell")       # CD3 vs CD8 within T cells
fg_biaxial(res, "PTPRC", "COL1A1")                       # CD45 vs collagen, all cells
fg_explain(res, colnames(obj)[1])                # why a cell got its label

# Tune like a flow panel
res2 <- fg_gate(obj, context = "skin_cancer",
                thresholds = c(FOXP3 = 0.12, CD8A = 0.25),  # per-gene positive cut-offs
                cuts = "auto")                              # or per-gene automatic splits

# Use your own (edited) copy of the marker workbook
gates <- fg_read_workbook("BM_Immune_Cell_Markers.xlsx")
res3 <- fg_gate(obj, gates = gates)

## SingleCellExperiment: same calls; fg_* columns go to colData(sce)
# sce <- scFlowGate(sce, assay = "logcounts", reduction = "PCA")
