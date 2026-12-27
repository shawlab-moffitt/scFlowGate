# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("shipped gate tables load and are consistent", {
  g <- fg_load_gates()
  lg <- fg_lineage_gates()
  expect_true(all(c("lineage", "cell_type", "marker", "genes", "expression") %in% names(g)))
  expect_equal(length(unique(g$cell_type)), 89)
  expect_true(all(unique(g$lineage) %in% lg$lineage))
  expect_true(all(lg$level1 %in% c("Immune", "Non-immune")))
  expect_output(fg_gate_tree(), "T cell")
})

test_that("the workbook copy reads back to the same gates", {
  skip_if_not_installed("readxl")
  xl <- system.file("extdata", "BM_Immune_Cell_Markers.xlsx", package = "scFlowGate")
  expect_true(file.exists(xl))
  g2 <- fg_read_workbook(xl)
  g <- fg_load_gates()
  expect_setequal(unique(g2$cell_type), unique(g$cell_type))
  expect_equal(nrow(g2), nrow(g))
})

test_that("compatibility matrix is symmetric", {
  cm <- fg_lineage_compat()
  expect_true(isSymmetric(cm))
  expect_true(cm["T cell", "NK cell / ILC"])
  expect_false(cm["T cell", "Keratinocyte / epithelial"])
})
