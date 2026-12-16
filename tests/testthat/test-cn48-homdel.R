test_that("CN48 counts zero-copy segments as homozygous deletions", {
  seg <- data.frame(
    Chromosome = "chr1",
    Start.bp = c(1, 200001, 3200001),
    End.bp = c(99999, 1199999, 4200001),
    modal_cn = 0,
    minor_cn = 0,
    sample = "S1"
  )

  cn <- read_copynumber(
    seg,
    add_loh = TRUE,
    join_adj_seg = FALSE,
    skip_annotation = TRUE,
    genome_build = "hg38"
  )

  result <- sigminer:::get_matrix_mutex_sv(cn@data)

  expect_false("CN" %in% names(cn@data))
  expect_equal(result$data$.LOHstatus, rep("homdel", 3))
  expect_equal(
    unname(result$CN_48["S1", c(
      "0:homdel:0-100Kb",
      "0:homdel:100Kb-1Mb",
      "0:homdel:>1Mb"
    )]),
    c(1, 1, 1)
  )
  expect_equal(sum(result$CN_48["S1", ]), 3)
})

test_that("CN48 tallies preserve homozygous deletions and other copy-number states", {
  seg <- data.frame(
    Chromosome = rep("chr1", 5),
    Start.bp = c(1, 200001, 3200001, 4200001, 6200001),
    End.bp = c(99999, 1199999, 3300000, 4300000, 7300000),
    modal_cn = c(0, 0, 1, 2, 3),
    minor_cn = c(0, 0, 0, 1, 0),
    sample = "S1"
  )

  cn <- read_copynumber(
    seg,
    add_loh = TRUE,
    join_adj_seg = FALSE,
    skip_annotation = TRUE,
    genome_build = "hg38"
  )
  tally <- sig_tally(cn, method = "S")

  expect_equal(
    unname(tally$all_matrices$CN_48["S1", c(
      "0:homdel:0-100Kb",
      "0:homdel:100Kb-1Mb",
      "1:LOH:0-100Kb",
      "2:het:0-100Kb",
      "3-4:LOH:1Mb-10Mb"
    )]),
    c(1, 1, 1, 1, 1)
  )
  expect_equal(sum(tally$all_matrices$CN_48["S1", ]), 5)
})
