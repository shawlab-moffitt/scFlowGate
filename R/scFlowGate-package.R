# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
#' scFlowGate: flow-cytometry-style hierarchical gating of single-cell RNA-seq
#'
#' scFlowGate annotates cells the way a cytometrist gates them:
#' \enumerate{
#'   \item CD45 (PTPRC)+ immune vs CD45- non-immune, with back-gating rescue of
#'     CD45-dim immune cells;
#'   \item lineage gates (e.g. CD3+ T cells, CD19/CD79+ B cells, KRT5/14+ keratinocytes);
#'   \item cell-type gates read from a curated marker table of 89 bone-marrow, blood,
#'     skin-resident, skin-cancer, fibroblast-subtype and adipose cell types
#'     (\code{inst/extdata/BM_Immune_Cell_Markers.xlsx}).
#' }
#' Each marker gene is read as a kNN-smoothed pseudo-intensity (0-1) and called
#' negative, positive or bright with flow-style cut-offs, in the spirit of scGate.
#' Whole clusters can be gated from their percent-positive profile, and a lineage-mismatch
#' QC flags multi-lineage cells (possible doublets) and mixed clusters.
#'
#' Main functions: \code{\link{scFlowGate}}, \code{\link{fg_gate}},
#' \code{\link{fg_cluster_annotate}}, \code{\link{fg_qc_plot}}, \code{\link{fg_biaxial}},
#' \code{\link{fg_marker_check}}, \code{\link{fg_gate_tree}}.
#'
#' @keywords internal
#' @importFrom methods as
"_PACKAGE"

utils::globalVariables(c("x", "y", "col", "t", "hj", "cluster", "frac", "lineage"))
