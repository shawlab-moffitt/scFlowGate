# SPDX-License-Identifier: BSD-3-Clause
# Copyright 2026 Moffitt Cancer Center
toy_gtf <- function(strand = "+") {
  # five exons: up (1000-1100), A, B, C, down (5000-5100); transcripts RABC, RB, RO
  ex <- list(up = c(1000, 1100), A = c(2000, 2200), B = c(3000, 3150), C = c(4000, 4140),
             down = c(5000, 5100), first = c(100, 200), last = c(9000, 9500))
  if (strand == "-") ex <- lapply(ex, function(x) rev(20000 - x))
  tx <- list(T_RABC = c("first", "up", "A", "B", "C", "down", "last"),
             T_RB = c("first", "up", "B", "down", "last"),
             T_RO = c("first", "up", "down", "last"))
  lines <- unlist(lapply(names(tx), function(t) vapply(tx[[t]], function(e)
    paste("chr1", "TEST", "exon", ex[[e]][1], ex[[e]][2], ".", strand, ".",
          sprintf('gene_id "G1"; transcript_id "%s"; gene_name "PTPRC"; transcript_type "protein_coding";', t),
          sep = "\t"), "")))
  f <- tempfile(fileext = ".gtf"); writeLines(lines, f); list(file = f, ex = ex)
}

test_that("cassette exons are found in a GTF on both strands", {
  for (st in c("+", "-")) {
    tg <- toy_gtf(st)
    e <- fg_ptprc_exons(gtf = tg$file)
    expect_equal(e$role, c("up", "A", "B", "C", "down"))
    expect_equal(c(e["A", "start"], e["A", "end"]), sort(tg$ex$A))
    expect_equal(c(e["down", "start"], e["down", "end"]), sort(tg$ex$down))
    j <- attr(e, "junctions")
    expect_equal(nrow(j), 10)
    expect_true(all(j$end > j$start))
  }
  tg <- toy_gtf("+"); j <- attr(fg_ptprc_exons(gtf = tg$file), "junctions")
  expect_equal(j$id[j$type == "up-down"], "chr1:1101-4999")
})

test_that("junction rows are matched across naming styles and off-by-one", {
  e <- fg_ptprc_exons(exons = data.frame(role = c("up", "A", "B", "C", "down"), chr = "chr1",
        start = c(1000, 2000, 3000, 4000, 5000), end = c(1100, 2200, 3150, 4140, 5100), strand = "+"))
  m <- Matrix::Matrix(matrix(c(5, 0, 2, 3, 0, 7), 3, 2, byrow = TRUE,
        dimnames = list(c("1:1101-1999", "chr1_2201_2999", "chr1:1100-4998"), c("c1", "c2"))), sparse = TRUE)
  iso <- fg_ptprc_isoforms(m, e, tolerance = 1)
  expect_equal(unname(iso$counts["up-A", ]), c(5, 0))
  expect_equal(unname(iso$counts["A-B", ]), c(2, 3))
  expect_equal(unname(iso$counts["up-down", ]), c(0, 7))
})

test_that("isoform junctions improve naive vs memory calls and are reported per cluster", {
  sim <- fg_simulate(n_per_type = 40, context = "blood", seed = 2)
  js <- fg_simulate_ptprc_junctions(sim$truth, seed = 2, molecules = 6)
  iso <- fg_ptprc_isoforms(js$junctions, js$exons)
  res <- fg_gate(sim$counts, context = "blood", clusters = sim$truth, verbose = FALSE)
  res2 <- fg_gate(sim$counts, context = "blood", clusters = sim$truth, isoform = iso, verbose = FALSE)
  g <- fg_load_gates()
  sel <- sim$truth %in% unique(g$cell_type[g$marker_kind == "Isoform"])
  expect_gt(mean(res2$calls$fg_cell_type[sel] == sim$truth[sel]),
            mean(res$calls$fg_cell_type[sel] == sim$truth[sel]))
  expect_true(all(c("fg_cell_type_rna", "fg_iso_CD45RA", "fg_iso_CD45RO", "fg_iso_changed",
                    "fg_qc_isoform_conflict") %in% names(res2$calls)))
  expect_true(all(c("iso_CD45RA", "iso_CD45RO", "iso_reads") %in% names(res2$clusters)))
  nv <- res2$clusters["Naive CD4 T cell", ]; tm <- res2$clusters["Effector memory CD4 T cell (TEM)", ]
  expect_gt(nv$iso_CD45RA, 0.4); expect_lt(tm$iso_CD45RA, 0.2); expect_gt(tm$iso_CD45RO, 0.4)
})
