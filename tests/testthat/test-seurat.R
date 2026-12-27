# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("Seurat objects are read and annotated", {
  skip_if_not_installed("SeuratObject")
  sim <- fg_simulate(n_per_type = 20, context = "blood", seed = 7)
  obj <- SeuratObject::CreateSeuratObject(counts = sim$counts)
  obj$truth <- sim$truth
  obj <- scFlowGate(obj, context = "blood", clusters = "truth", verbose = FALSE)
  expect_true(all(c("fg_cell_type", "fg_lineage", "fg_qc_flag", "fg_cluster_cell_type") %in%
                  colnames(obj[[]])))
  expect_s3_class(obj@misc$scFlowGate$clusters, "data.frame")
})
