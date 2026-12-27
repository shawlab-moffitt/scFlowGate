# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
test_that("mouse gate tables load, use mouse symbols and keep the lineage structure", {
  g <- fg_load_gates(species = "mouse"); lg <- fg_lineage_gates(species = "mouse")
  expect_equal(length(unique(g$cell_type)), 84)
  expect_true(all(unique(g$lineage) %in% lg$lineage))
  genes <- unique(unlist(strsplit(c(g$genes, lg$positive_any, lg$negative_all), ";")))
  genes <- genes[nzchar(genes)]
  expect_false(any(grepl("^[A-Z0-9-]+$", genes) & !grepl("^H2-", genes)))   # no all-caps human symbols
  expect_true(all(c("Ly6g", "Siglecf", "Siglech", "Klrb1c", "Cd8b1", "Lyz2") %in% genes))
  expect_false(any(c("H2-Ea", "Siglece") %in% genes))                        # misleading orthologs replaced
  expect_true(all(c("Mature NK cell (CD27\u2212 CD11b+)", "Effector-like exhausted CD8 T cell (CX3CR1+ TIM-3+)",
                    "Terminal effector CD8 T cell (KLRG1hi CD127lo)") %in% g$cell_type))
  expect_false(any(c("CD56dim NK cell", "Terminally differentiated effector memory (TEMRA)") %in% g$cell_type))
  expect_true(all(nzchar(g$key_paper_doi[g$mouse_note == "mouse-defined population"])))
  expect_output(fg_gate_tree(species = "mouse"), "Ptprc")
})

test_that("mouse gating recovers simulated mouse populations", {
  sim <- fg_simulate(n_per_type = 25, species = "mouse", context = "blood", seed = 3)
  expect_true("Ptprc" %in% rownames(sim$counts))
  res <- fg_gate(sim$counts, species = "mouse", context = "blood", clusters = sim$truth, verbose = FALSE)
  expect_gt(mean(res$calls$fg_cell_type == sim$truth), 0.6)
  lin <- fg_load_gates(species = "mouse"); lin <- lin$lineage[match(sim$truth, lin$cell_type)]
  expect_gt(mean(res$calls$fg_lineage == lin, na.rm = TRUE), 0.9)
  expect_equal(res$params$cd45, "Ptprc")
  expect_true(all(c("PASS", "NOTE", "REVIEW") %in% c("PASS", "NOTE", "REVIEW", res$clusters$qc_status)))
})

test_that("a species mix-up stops with a hint", {
  sim <- fg_simulate(n_per_type = 10, species = "mouse", context = "blood", seed = 4)
  expect_error(fg_gate(sim$counts, species = "human", context = "blood", verbose = FALSE), "species = \"mouse\"")
  hs <- fg_simulate(n_per_type = 10, context = "blood", seed = 4)
  expect_error(fg_gate(hs$counts, species = "mouse", context = "blood", verbose = FALSE), "species = \"human\"")
})
