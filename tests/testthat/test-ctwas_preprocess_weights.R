test_that("preprocess_weights with PredictDB weights works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))

  expected_weights <- readRDS("LDL_example.preprocessed.liver.weights.RDS")

  weight_file <- system.file("extdata/sample_data", "expression_Liver.db", package = "ctwas")

  capture.output({
      weights <- preprocess_weights(weight_file,
                                    region_info,
                                    z_snp$id,
                                    snp_map,
                                    type = "expression",
                                    context = "liver",
                                    weight_format = "PredictDB",
                                    drop_strand_ambig = TRUE,
                                    scale_predictdb_weights = TRUE,
                                    load_predictdb_LD = TRUE,
                                    filter_protein_coding_genes = TRUE,
                                    varID_converter_fun = convert_to_ukb_varIDs,
                                    ncore = 1)
  })

  expect_equal(weights, expected_weights)

})

test_that("preprocess_weights with multiple PredictDB weights works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))

  expected_weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))

  capture.output({
    weight_liver_file <- system.file("extdata/sample_data", "expression_Liver.db", package = "ctwas")
    weights_liver <- preprocess_weights(weight_liver_file,
                                        region_info,
                                        z_snp$id,
                                        snp_map,
                                        type = "expression",
                                        context = "liver",
                                        weight_name = "liver_expression",
                                        varID_converter_fun = convert_to_ukb_varIDs,
                                        ncore = 1)

    weight_adipose_file <- system.file("extdata/sample_data", "expression_Adipose_Subcutaneous.db", package = "ctwas")
    weights_adipose <- preprocess_weights(weight_adipose_file,
                                          region_info,
                                          z_snp$id,
                                          snp_map,
                                          type = "expression",
                                          context = "adipose",
                                          weight_name = "adipose_expression",
                                          varID_converter_fun = convert_to_ukb_varIDs,
                                          ncore = 1)
    weights <- c(weights_liver, weights_adipose)
  })

  expect_equal(weights, expected_weights)

})

test_that("preprocess_weights with FUSION weights works", {

  weight_dir <- "/project/mstephens/causalTWAS/apa_models/Heart_Atrial_Appendage/Heart_Atrial_Appendage/"
  skip_if_no_weight(weight_dir)

  LD_map <- readRDS(system.file("extdata/sample_data", "LDL_example.LD_map.RDS", package = "ctwas"))
  skip_if_no_LD_file(LD_map$LD_file)

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))

  expected_weights <- readRDS("APA.Heart_Atrial_Appendage.preprocessed.fusion.weights.RDS")

  capture.output({
    weights <- preprocess_weights(weight_dir,
                                  region_info,
                                  z_snp$id,
                                  snp_map,
                                  LD_map,
                                  type = "APA",
                                  context = "Heart_Atrial_Appendage",
                                  weight_name = "Heart_Atrial_Appendage_APA",
                                  weight_format = "FUSION",
                                  fusion_method = "enet",
                                  fusion_genome_version = "b38",
                                  drop_strand_ambig = TRUE,
                                  scale_predictdb_weights = FALSE,
                                  load_predictdb_LD = FALSE,
                                  filter_protein_coding_genes = FALSE,
                                  varID_converter_fun = convert_to_ukb_varIDs,
                                  ncore = 1)
  })

  expect_equal(weights, expected_weights)

})

test_that("process_weights keeps the top n SNPs with the largest abs(weights)", {

  # gene1 has 7 SNPs, gene2 has 3 SNPs
  weight <- c(0.1, 0.5, -0.3, 0.05, 0.4, -0.2, 0.02)
  make_weight_table <- function(gene, idx) {
    data.frame(gene = gene, rsid = paste0("rs", idx), varID = paste0("chr1_", idx, "_G_A_b38"),
               ref_allele = "G", eff_allele = "A", weight = weight[idx])
  }
  weight_table <- rbind(make_weight_table("gene1", 1:7), make_weight_table("gene2", 1:3))
  snp_info <- data.frame(chrom = 1, id = paste0("rs", 1:7), pos = 1:7,
                         alt = "A", ref = "G", variance = 1)

  run_process_weights <- function(gene, top_n_snps) {
    process_weights(gene, type = "expression", context = "liver",
                    weight_name = "liver_expression", weight_table = weight_table,
                    cov_table = NULL, snp_info = snp_info,
                    weight_format = "PredictDB", top_n_snps = top_n_snps)
  }

  # keep the top 5 SNPs in gene1
  res <- run_process_weights("gene1", 5)
  expect_equal(res$wgt[, "weight"], c(rs2 = 0.5, rs5 = 0.4, rs3 = -0.3, rs6 = -0.2, rs1 = 0.1))
  expect_equal(res$n_wgt, 5)
  expect_equal(c(res$p0, res$p1), c(1, 6))

  # keep all SNPs in gene2, as it has fewer than 5 SNPs
  res <- run_process_weights("gene2", 5)
  expect_equal(res$wgt[, "weight"], c(rs2 = 0.5, rs3 = -0.3, rs1 = 0.1))
  expect_equal(res$n_wgt, 3)

  # weights are still a matrix with one SNP
  res <- run_process_weights("gene1", 1)
  expect_equal(res$wgt, matrix(0.5, dimnames = list("rs2", "weight")))
})

test_that("preprocess_weights computes weight LD from reference LD in mtx format", {
  set.seed(1)
  p <- 5
  sids <- paste0("rs", seq_len(p))
  snp_info <- data.frame(chrom = 1, id = sids, pos = seq_len(p), alt = "A", ref = "G")
  R <- cor(matrix(rnorm(100 * p), ncol = p))

  # save the same LD matrix as RDS and mtx files
  test_dir <- tempfile()
  weight_dir <- file.path(test_dir, "weights")
  dir.create(weight_dir, recursive = TRUE)
  on.exit(unlink(test_dir, recursive = TRUE))
  LD_files <- file.path(test_dir, c("LD.RDS", "LD.mtx"))
  SNP_file <- file.path(test_dir, "LD.Rvar")
  saveRDS(R, LD_files[1])
  Matrix::writeMM(Matrix::Matrix(R, sparse = TRUE), LD_files[2])
  write.table(snp_info, SNP_file, sep = "\t", quote = FALSE, row.names = FALSE)

  # FUSION weights of one gene with three SNPs
  snps <- data.frame(chrom = 1, rsid = sids[1:3], cm = 0, pos = 1:3, alt = "A", ref = "G")
  wgt.matrix <- cbind(lasso = c(0.1, 0.3, -0.2))
  cv.performance <- rbind(rsq = c(lasso = 0.1), pval = 0.01)
  save(snps, wgt.matrix, cv.performance, file = file.path(weight_dir, "gene1.wgt.RDat"))

  run_preprocess_weights <- function(LD_file, LD_format) {
    capture.output({
      weights <- preprocess_weights(weight_dir,
                                    region_info = data.frame(chrom = 1, start = 1, stop = 10, region_id = "region1"),
                                    gwas_snp_ids = sids,
                                    snp_map = list(region1 = snp_info),
                                    LD_map = data.frame(region_id = "region1", LD_file = LD_file, SNP_file = SNP_file),
                                    type = "expression", context = "liver",
                                    weight_format = "FUSION", fusion_method = "lasso",
                                    LD_format = LD_format)
    })
    weights
  }

  weights_mtx <- run_preprocess_weights(LD_files[2], "mtx")
  expect_equal(weights_mtx[["gene1|liver_expression"]]$R_wgt,
               matrix(R[1:3, 1:3], nrow = 3, dimnames = list(sids[1:3], sids[1:3])))
  expect_equal(weights_mtx, run_preprocess_weights(LD_files[1], "rds"))
})
