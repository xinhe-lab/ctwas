test_that("load_weights works for predictDB weights", {

  weight_file <- system.file("extdata/sample_data", "expression_Liver.db", package = "ctwas")
  expected_weights <- readRDS("expression_Liver.loaded.predictdb.weights.RDS")

  capture.output({
    loaded_weights <- load_weights(weight_file,
                                   weight_format = "PredictDB")
  })

  expect_equal(loaded_weights, expected_weights)

})

test_that("load_weights works for FUSION weights", {

  weight_dir <- "/project/mstephens/causalTWAS/apa_models/Heart_Atrial_Appendage/Heart_Atrial_Appendage/"
  skip_if_no_weight(weight_dir)

  expected_weights <- readRDS("Heart_Atrial_Appendage.loaded.fusion.weights.RDS")

  capture.output({
    loaded_weights <- load_weights(weight_dir,
                                   weight_format = "FUSION",
                                   fusion_method = "enet",
                                   fusion_genome_version = "b38")
  })

  expect_equal(loaded_weights, expected_weights)

})

test_that("trim_weights works", {

  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))

  weights <- readRDS("LDL_example.preprocessed.liver.weights.RDS")
  expected_trimmed_weights <- readRDS("LDL_example.preprocessed.trimmed.liver.weights.RDS")

  capture.output({
    trimmed_weights <- trim_weights(weights, snp_map, z_snp$id, top_n_snps = 2)
  })

  # saveRDS(trimmed_weights, "LDL_example.preprocessed.trimmed.liver.weights.RDS")

  expect_equal(trimmed_weights, expected_trimmed_weights)

})

test_that("subset_weights works", {

  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  expected_weights_subset <- readRDS("LDL_example.preprocessed.subset.liver.expression.weights.RDS")

  capture.output({
    weights_subset <- subset_weights(weights, names = "liver|expression", select_by = "group")
  })

  # saveRDS(weights_subset, "LDL_example.preprocessed.subset.liver.expression.weights.RDS")

  expect_equal(weights_subset, expected_weights_subset)

})


test_that("load_fusion_wgt_data selects the model with the smallest p-value for best.cv", {

  snps <- data.frame(chrom = 1, rsid = paste0("rs", 1:3), cm = 0, pos = 1:3, alt = "A", ref = "G")
  wgt.matrix <- cbind(lasso = c(0.1, 0, 0.2), enet = c(0.1, 0.3, 0.2), top1 = c(1, 3, 2))
  # enet has the smallest p-value
  cv.performance <- rbind(rsq = c(lasso = 0.05, enet = 0.1, top1 = 0.02),
                          pval = c(0.01, 0.001, 0.2))
  wgt_file <- tempfile(fileext = ".wgt.RDat")
  on.exit(unlink(wgt_file))
  save(snps, wgt.matrix, cv.performance, file = wgt_file)

  res <- load_fusion_wgt_data(wgt_file, "gene1", fusion_method = "best.cv")
  expect_equal(res$fusion_method, "enet")
  expect_equal(res$weight_table$rsid, c("rs1", "rs2", "rs3"))
  expect_equal(res$weight_table$weight, c(0.1, 0.3, 0.2))
  expect_equal(res, load_fusion_wgt_data(wgt_file, "gene1", fusion_method = "enet"))
})
