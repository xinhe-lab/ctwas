test_that("preprocess_z_snp works", {

  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.z_snp.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  expected_preprocessed_z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))

  capture.output({
    preprocessed_z_snp <- preprocess_z_snp(z_snp, snp_map,
                                           drop_multiallelic = TRUE,
                                           drop_strand_ambig = TRUE,
                                           varID_converter_fun = convert_to_ukb_varIDs)

    preprocessed_z_snp2 <- preprocess_z_snp(z_snp, snp_map,
                                           drop_multiallelic = TRUE,
                                           drop_strand_ambig = TRUE,
                                           varID_converter_fun = NULL)
  })

  expect_equal(preprocessed_z_snp, expected_preprocessed_z_snp)

})

test_that("preprocess_z_snp only removes SNPs with missing values", {

  snp_map <- list(region1 = data.frame(chrom = 1, id = paste0("rs", 1:4), pos = 1:4,
                                       alt = "A", ref = "G"))
  # the alleles of rs4 are flipped compared with the reference
  z_snp <- data.frame(id = paste0("rs", 1:4),
                      A1 = c("A", "A", "A", "G"),
                      A2 = c("G", "G", "G", "A"),
                      z = c(1, 2, 3, 4))
  expected_z_snp <- data.frame(id = paste0("rs", 1:4), A1 = "A", A2 = "G", z = c(1, 2, 3, -4))

  run_preprocess <- function(z_snp) {
    capture.output(res <- preprocess_z_snp(z_snp, snp_map))
    res
  }
  expect_equal(run_preprocess(z_snp), expected_z_snp)

  # missing ID, alleles or z-score
  for (column in c("id", "A1", "A2", "z")) {
    z_snp_missing <- z_snp
    z_snp_missing[2, column] <- NA
    expect_equal(run_preprocess(z_snp_missing), expected_z_snp[-2, ], ignore_attr = "row.names")
  }

  # missing allele and missing z-score in different SNPs
  z_snp_missing <- z_snp
  z_snp_missing$A1[2] <- NA
  z_snp_missing$z[3] <- NA
  expect_equal(run_preprocess(z_snp_missing), expected_z_snp[c(1, 4), ], ignore_attr = "row.names")

  # other columns are dropped, and do not affect the result
  z_snp_extra <- cbind(z_snp, N = c(100, NA, 100, 100))
  expect_equal(run_preprocess(z_snp_extra), expected_z_snp)

})

test_that("read_gwas works", {

  gwas <- readRDS(system.file("extdata/sample_data", "LDL_example.gwas.sumstats.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  expected_z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.z_snp.RDS", package = "ctwas"))

  capture.output({
    z_snp <- read_gwas(gwas, id = 'rsid', A1 = 'ALT', A2 = 'REF',
                       beta = 'ES', se = 'SE')
  })

  expect_equal(z_snp, expected_z_snp)

})
