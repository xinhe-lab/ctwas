test_that("summarize_param works", {

  gwas_n <- 343621
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_noLD_res.RDS", package = "ctwas"))
  param <- ctwas_res$param

  expected_ctwas_parameters <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_parameters.RDS", package = "ctwas"))

  ctwas_parameters <- summarize_param(param, gwas_n)
  # saveRDS(ctwas_parameters, "inst/extdata/sample_data/LDL_example.ctwas_parameters.RDS")

  expect_equal(ctwas_parameters, expected_ctwas_parameters)

})

test_that("one-sided z-tests for enrichment use the direction of the effect", {
  # group1 is enriched and group2 is depleted, compared with SNPs
  group_prior <- c(group1 = 0.003, group2 = 0.0003, SNP = 0.001)
  group_size <- c(group1 = 10000, group2 = 10000, SNP = 1e6)

  run_z_test <- function(alternative) {
    compute_enrichment_test(group_prior, group_size,
                            enrichment_test = "z", alternative = alternative)
  }
  greater <- run_z_test("greater")
  less <- run_z_test("less")
  two_sided <- run_z_test("two.sided")
  z <- greater$log_enrichment / greater$se

  expect_equal(greater$p.value, pnorm(z, lower.tail = FALSE))
  expect_equal(less$p.value, pnorm(z))
  expect_equal(two_sided$p.value, 2 * pnorm(-abs(z)))

  expect_lt(greater$p.value[["group1"]], 0.05)
  expect_gt(greater$p.value[["group2"]], 0.95)
  expect_gt(less$p.value[["group1"]], 0.95)
  expect_lt(less$p.value[["group2"]], 0.05)
})

test_that("Fisher and G tests for enrichment compare causal and non-causal variables", {
  # 30 of 1000 genes and 1000 of 100000 SNPs are causal
  group_prior <- c(group1 = 0.03, SNP = 0.01)
  group_size <- c(group1 = 1000, SNP = 100000)
  expected_table <- rbind(c(30, 970), c(1000, 99000))

  fisher_res <- compute_enrichment_test(group_prior, group_size,
                                        enrichment_test = "fisher", alternative = "greater")
  expect_equal(fisher_res$p.value[["group1"]],
               fisher.test(expected_table, alternative = "greater")$p.value)

  # g.test() warns that fisher.test() is more reliable for 2 x 2 tables
  G_res <- suppressWarnings(compute_enrichment_test(group_prior, group_size,
                                                    enrichment_test = "G", alternative = "two.sided"))
  expected_counts <- outer(rowSums(expected_table), colSums(expected_table)) / sum(expected_table)
  G <- 2 * sum(expected_table * log(expected_table / expected_counts))
  expect_equal(G_res$p.value[["group1"]], pchisq(G, df = 1, lower.tail = FALSE))

  # enrichment is a relative risk
  expect_equal(fisher_res$log_enrichment[["group1"]], log(3))
})

test_that("one-sided G-tests for enrichment use the direction of the effect", {
  # group1 is enriched and group2 is depleted, compared with SNPs
  group_prior <- c(group1 = 0.003, group2 = 0.0003, SNP = 0.001)
  group_size <- c(group1 = 10000, group2 = 10000, SNP = 1e6)

  run_G_test <- function(alternative) {
    # g.test() warns that fisher.test() is more reliable for 2 x 2 tables
    res <- suppressWarnings(
      compute_enrichment_test(group_prior, group_size,
                              enrichment_test = "G", alternative = alternative,
                              include_test_result = TRUE))
    # p-values in the full test results should match
    expect_equal(sapply(res$test_res, function(x) unname(x$p.value)), res$p.value)
    res$p.value
  }
  greater <- run_G_test("greater")
  less <- run_G_test("less")
  two_sided <- run_G_test("two.sided")

  # half of the two-sided p-value in the direction of the effect
  expect_equal(greater[["group1"]], two_sided[["group1"]] / 2)
  expect_equal(less[["group2"]], two_sided[["group2"]] / 2)
  expect_equal(greater + less, c(group1 = 1, group2 = 1))

  expect_lt(greater[["group1"]], 0.05)
  expect_gt(greater[["group2"]], 0.95)
})
