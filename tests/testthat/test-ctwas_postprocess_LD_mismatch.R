test_that("postprocess_LD_mismatch works", {

  LD_map <- readRDS(system.file("extdata/sample_data", "LDL_example.LD_map.RDS", package = "ctwas"))
  skip_if_no_LD_file(LD_map$LD_file)

  gwas_n <- 343621
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_res.RDS", package = "ctwas"))
  z_gene <- ctwas_res$z_gene
  region_data <- ctwas_res$region_data
  group_prior <- ctwas_res$param$group_prior
  group_prior_var <- ctwas_res$param$group_prior_var
  finemap_res <- ctwas_res$finemap_res
  susie_alpha_res <- ctwas_res$susie_alpha_res

  expected_LD_diagnosis_res <- readRDS("LDL_example.LD_diagnosis_res.RDS")

  capture.output({
    set.seed(99)
    postprocess_LD_mismatch_res <- postprocess_LD_mismatch(region_data,
                                                           z_snp,
                                                           weights,
                                                           LD_map,
                                                           snp_map,
                                                           gwas_n,
                                                           finemap_res,
                                                           susie_alpha_res,
                                                           group_prior = group_prior,
                                                           group_prior_var = group_prior_var,
                                                           min_nonSNP_PIP = 0.8,
                                                           filter_cs = TRUE,
                                                           p_diff_thresh = 5e-6,
                                                           pip_thresh = 0.5,
                                                           plot = FALSE,
                                                           maxSNP = 20000,
                                                           ncore = 1)
  })

  problematic_snps <- postprocess_LD_mismatch_res$problematic_snps
  flipped_snps <- postprocess_LD_mismatch_res$flipped_snps
  condz_stats <- postprocess_LD_mismatch_res$condz_stats

  # saveRDS(postprocess_LD_mismatch_res, "LDL_example.postprocess_LD_mismatch_res.RDS")

  expect_equal(postprocess_LD_mismatch_res$problematic_snps, expected_LD_diagnosis_res$problematic_snps)
  expect_equal(postprocess_LD_mismatch_res$condz_stats$p_diff, expected_LD_diagnosis_res$condz_stats$p_diff)
  expect_equal(postprocess_LD_mismatch_res$flipped_snps, expected_LD_diagnosis_res$flipped_snps)

})


test_that("postprocess_LD_mismatch works with different LD formats", {
  set.seed(1)
  n <- 1000
  p <- 20
  sids <- paste0("rs", seq_len(p))
  gid <- "gene1|liver_expression"
  group <- "liver|expression"

  # simulate genotypes and z-scores, rs5 is causal
  X <- matrix(rnorm(n * p), nrow = n)
  R <- cor(X)
  z <- drop(cor(X, 0.3 * X[, 5] + rnorm(n))) * sqrt(n)

  # save the same LD matrix as RDS and csv files
  LD_files <- tempfile(c("LD", "LD"), fileext = c(".RDS", ".csv"))
  SNP_file <- tempfile(fileext = ".Rvar")
  on.exit(unlink(c(LD_files, SNP_file)))
  saveRDS(R, LD_files[1])
  write.csv(R, LD_files[2], row.names = FALSE)
  snp_info <- data.frame(chrom = 1, id = sids, pos = seq_len(p), alt = "A", ref = "G")
  write.table(snp_info, SNP_file, sep = "\t", quote = FALSE, row.names = FALSE)

  z_gene <- data.frame(id = gid, z = z[5], type = "expression", context = "liver", group = group)
  z_snp <- data.frame(id = sids, z = z, type = "SNP", context = "SNP", group = "SNP")
  region_data <- list(region1 = list(region_id = "region1", thin = 1, gid = gid, sid = sids,
                                     z_gene = z_gene, z_snp = z_snp,
                                     types = c("expression", "SNP"), contexts = c("liver", "SNP"),
                                     groups = c(group, "SNP")))
  weights <- list(list(wgt = matrix(1, dimnames = list("rs5", "weight"))))
  names(weights) <- gid
  finemap_res <- data.frame(id = c(gid, sids), group = c(group, rep("SNP", p)),
                            region_id = "region1", z = c(z[5], z), susie_pip = c(0.9, rep(0.01, p)))
  susie_alpha_res <- data.frame(id = gid, region_id = "region1")

  # p_diff_thresh = 1: all SNPs are problematic, so that fine-mapping is rerun without LD
  run_postprocess <- function(LD_file, ...) {
    capture.output({
      res <- postprocess_LD_mismatch(region_data,
                                     z_snp = data.frame(id = sids, A1 = "A", A2 = "G", z = z),
                                     weights = weights,
                                     LD_map = data.frame(region_id = "region1", LD_file = LD_file, SNP_file = SNP_file),
                                     snp_map = list(region1 = snp_info),
                                     gwas_n = n,
                                     finemap_res = finemap_res,
                                     susie_alpha_res = susie_alpha_res,
                                     p_diff_thresh = 1, plot = FALSE, ...)
    })
    res
  }

  res_rds <- run_postprocess(LD_files[1])
  expect_equal(res_rds$problematic_genes, gid)

  # same results from csv file, with small numerical differences
  res_csv <- run_postprocess(LD_files[2], LD_format = "csv")
  expect_equal(res_csv, res_rds, tolerance = 1e-5)

  # user defined functions to load LD matrix and SNP information
  res_custom <- run_postprocess(LD_files[2], LD_format = "custom",
                                LD_loader_fun = function(file) as.matrix(read.csv(file)),
                                snpinfo_loader_fun = function(file) read.table(file, header = TRUE))
  expect_equal(res_custom, res_rds, tolerance = 1e-5)
})
