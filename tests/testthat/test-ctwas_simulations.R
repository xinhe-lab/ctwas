# LD reference: alleles of rs1 are flipped compared with the weights
ld_snpinfo <- data.frame(chrom = 1, id = c("rs1", "rs2", "rs3"), pos = c(100, 200, 300),
                         alt = c("G", "C", "A"), ref = c("A", "T", "T"))

test_that("read_weight_predictdb works", {
  tmp_dir <- tempfile("predictdb")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE))

  # rs3 is strand ambiguous, and gene3 is on another chromosome
  weight_table <- data.frame(gene = c("gene1", "gene1", "gene2", "gene2", "gene3"),
                             rsid = c("rs1", "rs2", "rs2", "rs3", "rs4"),
                             varID = c("chr1_100_G_A_b38", "chr1_200_T_C_b38", "chr1_200_T_C_b38",
                                       "chr1_300_T_A_b38", "chr2_100_G_A_b38"),
                             ref_allele = c("G", "T", "T", "T", "G"),
                             eff_allele = c("A", "C", "C", "A", "A"),
                             weight = c(0.5, -0.2, 0.3, 0.4, 0.1))
  weight_file <- file.path(tmp_dir, "liver.db")
  db <- RSQLite::dbConnect(RSQLite::SQLite(), weight_file)
  RSQLite::dbWriteTable(db, "weights", weight_table)
  RSQLite::dbDisconnect(db)

  capture.output({
    res <- read_weight_predictdb(weight_file, chrom = 1, ld_snpinfo, scale_by_ld_variance = FALSE)
    res_2cores <- read_weight_predictdb(weight_file, chrom = 1, ld_snpinfo,
                                        scale_by_ld_variance = FALSE, ncore = 2)
    # no genes on this chromosome
    res_chr3 <- read_weight_predictdb(weight_file, chrom = 3, ld_snpinfo, scale_by_ld_variance = FALSE)
  })

  expect_equal(names(res$exprlist), c("gene1|liver", "gene2|liver"))
  expect_equal(res$exprlist[["gene1|liver"]]$wgt[, "weight"], c(rs1 = -0.5, rs2 = -0.2))
  expect_equal(res$exprlist[["gene2|liver"]]$wgt["rs2", "weight"], 0.3)
  expect_equal(nrow(res$exprlist[["gene2|liver"]]$wgt), 1)
  expect_equal(res_2cores, res)
  expect_equal(length(res_chr3$exprlist), 0)
})

test_that("read_weight_fusion harmonizes weights", {
  tmp_dir <- tempfile("fusion")
  dir.create(file.path(tmp_dir, "liver"), recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE))

  snps <- data.frame(chrom = 1, id = c("rs1", "rs2", "rs3"), cm = 0, pos = c(100, 200, 300),
                     alt = c("A", "C", "A"), ref = c("G", "T", "T"))
  wgt.matrix <- cbind(lasso = c(0.5, -0.2, 0.1), top1 = c(2, 1, 0.5))
  rownames(wgt.matrix) <- snps$id
  cv.performance <- rbind(rsq = c(lasso = 0.2, top1 = 0.1), pval = c(0.01, 0.02))
  save(snps, wgt.matrix, cv.performance, file = file.path(tmp_dir, "liver", "gene1.wgt.RDat"))
  write.table(data.frame(WGT = "liver/gene1.wgt.RDat", ID = "gene1", CHR = 1, P0 = 100, P1 = 300),
              file.path(tmp_dir, "liver.pos"), row.names = FALSE, quote = FALSE)

  weight <- file.path(tmp_dir, "liver")
  capture.output({
    # drop strand ambiguous variants by default
    res <- read_weight_fusion(weight, chrom = 1, ld_snpinfo, method = "lasso")
    res_keep_ambig <- read_weight_fusion(weight, chrom = 1, ld_snpinfo, method = "lasso",
                                         strand_ambig_action = "none")
  })

  expect_equal(res$exprlist$gene1$wgt[, "lasso"], c(rs1 = -0.5, rs2 = -0.2))
  expect_equal(res_keep_ambig$exprlist$gene1$wgt[, "lasso"], c(rs1 = -0.5, rs2 = -0.2, rs3 = 0.1))
})
