# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("doublet and mixed clusters are flagged for review", {
  sim <- fg_simulate(n_per_type = 30, context = "skin_cancer", seed = 5)
  X <- sim$counts; truth <- sim$truth
  a <- which(truth == "CD8 tissue-resident memory T cell (TRM)")
  b <- which(truth == "Basal keratinocyte")
  D <- X[, a] + X[, b]; colnames(D) <- paste0("dbl", seq_along(a))
  X <- cbind(X, D); truth <- c(truth, rep("DOUBLET", length(a)))
  clus <- truth; clus[truth %in% c("Naive B cell", "Classical monocyte")] <- "MIXED"
  res <- fg_gate(X, context = "skin_cancer", clusters = clus, verbose = FALSE)
  tab <- res$clusters
  expect_equal(tab["DOUBLET", "qc_status"], "REVIEW")
  expect_equal(tab["MIXED", "qc_status"], "REVIEW")
  expect_gt(mean(res$calls$fg_qc_multi_lineage[truth == "DOUBLET"]), 0.8)
  expect_lt(mean(res$calls$fg_qc_multi_lineage[truth != "DOUBLET"]), 0.05)
  clean <- tab[!tab$cluster %in% c("DOUBLET", "MIXED"), ]
  expect_gt(mean(clean$cluster_cell_type == clean$cluster), 0.75)
})

test_that("QC plot builds", {
  skip_if_not_installed("ggplot2")
  sim <- fg_simulate(n_per_type = 15, context = "blood", seed = 6)
  res <- fg_gate(sim$counts, context = "blood", clusters = sim$truth, verbose = FALSE)
  expect_s3_class(fg_qc_plot(res), "ggplot")
})
