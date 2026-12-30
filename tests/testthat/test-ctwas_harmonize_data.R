test_that("harmonization only flips strand ambiguous variants with swapped alleles", {

  # reference alleles are A/T, A/T, C/G, C/G, A/G, A/G, A/G
  # GWAS alleles are:  match, swapped, match, swapped, match, swapped, swapped on the other strand
  ids <- paste0("rs", 1:7)
  snp_info <- data.frame(chrom = 1, id = ids, pos = 1:7,
                         alt = c("A", "A", "C", "C", "A", "A", "A"),
                         ref = c("T", "T", "G", "G", "G", "G", "G"))
  A1 <- c("A", "T", "C", "G", "A", "G", "C")
  A2 <- c("T", "A", "G", "C", "G", "A", "T")
  expected_sign <- c(1, -1, 1, -1, 1, -1, -1)
  ambiguous <- 1:4

  # z-scores
  z_snp <- data.frame(id = ids, A1 = A1, A2 = A2, z = 1:7)
  capture.output({
    res_keep <- harmonize_z(z_snp, snp_info, drop_strand_ambig = FALSE)
    res_drop <- harmonize_z(z_snp, snp_info, drop_strand_ambig = TRUE)
  })
  expect_equal(res_keep$z, 1:7 * expected_sign)
  expect_equal(res_drop$id, ids[-ambiguous])
  expect_equal(res_drop$z, (1:7 * expected_sign)[-ambiguous])

  # weights
  wgt.matrix <- matrix(1:7, dimnames = list(ids, "weight"))
  wgt.snpinfo <- data.frame(chrom = 1, id = ids, cm = 0, pos = 1:7, alt = A1, ref = A2)
  wgt_keep <- harmonize_weights(wgt.matrix, wgt.snpinfo, snp_info, drop_strand_ambig = FALSE)
  wgt_drop <- harmonize_weights(wgt.matrix, wgt.snpinfo, snp_info, drop_strand_ambig = TRUE)
  expect_equal(wgt_keep$wgt.matrix[, "weight"], setNames(1:7 * expected_sign, ids))
  expect_equal(wgt_drop$wgt.matrix[, "weight"], setNames(1:7 * expected_sign, ids)[-ambiguous])
})
