test_that("get_molecular_ids works with and without genes", {
  finemap_res <- data.frame(id = c("ENSG00000007384.15|liver_expression", "rs1"),
                            group = c("liver|expression", "SNP"))

  expect_identical(get_molecular_ids(finemap_res), c("ENSG00000007384.15", "rs1"))
  # SNPs only
  expect_identical(get_molecular_ids(finemap_res[2, ]), "rs1")
})

test_that("anno_susie works without genes", {
  sids <- c("rs1", "rs2", "rs3")
  susie_res <- list(pip = c(0.1, 0.2, 0.7),
                    mu = matrix(1:3, nrow = 1),
                    null_index = 0)

  # gids is NULL when snps_only = TRUE
  res <- anno_susie(susie_res, gids = NULL, sids = sids,
                    g_type = NULL, g_context = NULL, g_group = NULL)

  expect_identical(res$id, sids)
  expect_identical(res$molecular_id, sids)
  expect_true(all(res$group == "SNP"))
  expect_equal(res$susie_pip, susie_res$pip)
})

test_that("finemap_single_region_noLD works with snps_only = TRUE", {
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_noLD_res.RDS", package = "ctwas"))
  region_data <- ctwas_res$region_data
  region_id <- "16_71020125_72901251"
  # make sure that the region has genes to exclude
  expect_gt(length(region_data[[region_id]]$gid), 0)

  capture.output({
    res <- finemap_single_region_noLD(region_data, region_id,
                                      group_prior = ctwas_res$param$group_prior,
                                      group_prior_var = ctwas_res$param$group_prior_var,
                                      snps_only = TRUE)
  })

  expect_identical(res$susie_res_df$id, region_data[[region_id]]$sid)
  expect_identical(res$susie_res_df$molecular_id, region_data[[region_id]]$sid)
  expect_true(all(res$susie_res_df$group == "SNP"))
})
