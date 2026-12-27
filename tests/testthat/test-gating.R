# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("blood cells are gated to the right lineage and mostly the right type", {
  sim <- fg_simulate(n_per_type = 30, context = "blood", seed = 3)
  res <- fg_gate(sim$counts, context = "blood", verbose = FALSE)
  expect_s3_class(res, "fg_result")
  expect_equal(nrow(res$calls), ncol(sim$counts))
  g <- fg_load_gates()
  lin_true <- g$lineage[match(sim$truth, g$cell_type)]
  expect_gt(mean(res$calls$fg_lineage == lin_true, na.rm = TRUE), 0.95)
  expect_gt(mean(res$calls$fg_cell_type == sim$truth), 0.6)
  expect_s3_class(fg_summary(res), "data.frame")
  mc <- fg_marker_check(res, "Naive B cell")
  expect_true(all(c("marker", "expected", "pct_pos", "agrees") %in% names(mc)))
})

test_that("log-normalised input and explicit cell types work", {
  sim <- fg_simulate(n_per_type = 25, context = "blood", seed = 4)
  m <- sim$counts
  m <- m %*% Matrix::Diagonal(x = 1e4 / Matrix::colSums(m)); m@x <- log1p(m@x)
  dimnames(m) <- dimnames(sim$counts)
  cts <- c("Naive B cell", "Classical monocyte", "Naive CD8 T cell", "CD56dim NK cell")
  keep <- sim$truth %in% cts
  res <- fg_gate(m[, keep], cell_types = cts, verbose = FALSE)
  expect_gt(mean(res$calls$fg_cell_type == sim$truth[keep]), 0.8)
})

test_that("biaxial plot builds", {
  skip_if_not_installed("ggplot2")
  sim <- fg_simulate(n_per_type = 15, context = "blood", seed = 5)
  res <- fg_gate(sim$counts, context = "blood", verbose = FALSE)
  expect_s3_class(fg_biaxial(res, "CD3E", "CD8A"), "ggplot")
})
