test_that("finemap_regions_noLD works", {

  # finemap a single region with no-LD version
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_noLD_res.RDS", package = "ctwas"))
  expected_finemap_res <- ctwas_res$finemap_res
  expected_susie_alpha_res <- ctwas_res$susie_alpha_res

  screened_region_data <- ctwas_res$screen_res$screened_region_data
  param <- ctwas_res$param
  group_prior <- param$group_prior
  group_prior_var <- param$group_prior_var
  rm(ctwas_res)

  region_id <- sample(names(screened_region_data),1)
  expected_finemap_res <- expected_finemap_res[expected_finemap_res$region_id == region_id,]
  rownames(expected_finemap_res) <- NULL

  expected_susie_alpha_res <- expected_susie_alpha_res[expected_susie_alpha_res$region_id == region_id,]
  rownames(expected_susie_alpha_res) <- NULL

  capture.output({
    res <- finemap_regions_noLD(region_data = screened_region_data[region_id],
                                group_prior = group_prior,
                                group_prior_var = group_prior_var,
                                null_method = "ctwas")
    finemap_res <- res$finemap_res
    susie_alpha_res <- res$susie_alpha_res
    susie_res <- res$susie_res
  })

  expect_equal(finemap_res$susie_pip, expected_finemap_res$susie_pip)
  expect_equal(susie_alpha_res$susie_alpha, expected_susie_alpha_res$susie_alpha)

})

test_that("finemap_regions works", {

  # finemap a single region with LD
  LD_map <- readRDS(system.file("extdata/sample_data", "LDL_example.LD_map.RDS", package = "ctwas"))
  skip_if_no_LD_file(LD_map$LD_file)

  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))

  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_res.RDS", package = "ctwas"))
  expected_finemap_res <- ctwas_res$finemap_res
  expected_susie_alpha_res <- ctwas_res$susie_alpha_res
  screened_region_data <- ctwas_res$screen_res$screened_region_data
  param <- ctwas_res$param
  group_prior <- param$group_prior
  group_prior_var <- param$group_prior_var
  rm(ctwas_res)

  region_id <- sample(names(screened_region_data),1)
  expected_finemap_res <- expected_finemap_res[expected_finemap_res$region_id %in% region_id,]
  rownames(expected_finemap_res) <- NULL

  expected_susie_alpha_res <- expected_susie_alpha_res[expected_susie_alpha_res$region_id %in% region_id,]
  rownames(expected_susie_alpha_res) <- NULL

  capture.output({
    res <- finemap_regions(region_data = screened_region_data[region_id],
                           LD_map = LD_map,
                           weights = weights,
                           group_prior = group_prior,
                           group_prior_var = group_prior_var,
                           include_susie_result = TRUE,
                           null_method = "ctwas",
                           L = 5)
    finemap_res <- res$finemap_res
    susie_alpha_res <- res$susie_alpha_res
    susie_res <- res$susie_res
  })

  expect_equal(finemap_res$susie_pip, expected_finemap_res$susie_pip)
  expect_equal(susie_alpha_res$susie_alpha, expected_susie_alpha_res$susie_alpha)

})


test_that("finemap_regions_ser works", {

  # finemap a single region with no-LD version
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_noLD_res.RDS", package = "ctwas"))
  expected_finemap_res <- ctwas_res$finemap_res
  expected_susie_alpha_res <- ctwas_res$susie_alpha_res

  screened_region_data <- ctwas_res$screen_res$screened_region_data
  param <- ctwas_res$param
  group_prior <- param$group_prior
  group_prior_var <- param$group_prior_var
  rm(ctwas_res)

  region_id <- sample(names(screened_region_data),1)
  expected_finemap_res <- expected_finemap_res[expected_finemap_res$region_id == region_id,]
  rownames(expected_finemap_res) <- NULL

  expected_susie_alpha_res <- expected_susie_alpha_res[expected_susie_alpha_res$region_id == region_id,]
  rownames(expected_susie_alpha_res) <- NULL

  capture.output({
    ser_res <- finemap_regions_ser(region_data = screened_region_data[region_id],
                                   group_prior = group_prior,
                                   group_prior_var = group_prior_var,
                                   null_method = "ctwas")
  })
  expect_equal(ser_res$susie_pip, expected_finemap_res$susie_pip)

})


test_that("fine-mapping functions check for missing group_prior_var", {
  set.seed(1)
  p <- 5
  gid <- "gene1|liver_expression"
  sids <- paste0("rs", seq_len(p))
  gene_group <- "liver|expression"
  region_data <- list(region1 = list(
    region_id = "region1", thin = 1, gid = gid, sid = sids,
    z_gene = data.frame(id = gid, z = 4, type = "expression", context = "liver", group = gene_group),
    z_snp = data.frame(id = sids, z = rnorm(p), type = "SNP", context = "SNP", group = "SNP"),
    types = c("expression", "SNP"), contexts = c("liver", "SNP"), groups = c(gene_group, "SNP")))
  # LD files are not read, as the priors are checked first
  LD_map <- data.frame(region_id = "region1", LD_file = "LD.RDS", SNP_file = "LD.Rvar")
  weights <- list(list(wgt = matrix(1, dimnames = list("rs1", "weight"))))
  names(weights) <- gid

  group_prior <- c(0.01, 0.001)
  names(group_prior) <- c(gene_group, "SNP")
  group_prior_var <- c(20, 10)
  names(group_prior_var) <- c(gene_group, "SNP")

  # all fine-mapping functions, for all regions and for a single region
  finemap_funs <- list(
    function(...) finemap_regions(region_data, LD_map = LD_map, weights = weights, ...),
    function(...) finemap_regions_noLD(region_data, ...),
    function(...) finemap_regions_ser(region_data, ...),
    function(...) finemap_single_region(region_data, "region1", LD_map = LD_map, weights = weights, ...),
    function(...) finemap_single_region_noLD(region_data, "region1", ...),
    function(...) finemap_single_region_ser(region_data, "region1", ...))

  capture.output({
    # prior variance is missing for the gene group
    for (finemap_fun in finemap_funs) {
      expect_error(finemap_fun(group_prior = group_prior, group_prior_var = group_prior_var["SNP"]),
                   "Missing group_prior_var for group: liver|expression", fixed = TRUE)
    }

    # use uniform prior if only group_prior_var is available
    res <- finemap_regions_noLD(region_data, group_prior_var = group_prior_var, include_prior = TRUE)
    ser_res <- finemap_regions_ser(region_data, group_prior_var = group_prior_var)
  })
  expect_equal(res$finemap_res$prior_var, c(20, rep(10, p)))
  expect_equal(length(unique(res$finemap_res$prior)), 1)
  expect_equal(ser_res$susie_pip, res$finemap_res$susie_pip)
})

test_that("finemap_regions checks if the names of L match with region_data", {
  region_data <- list(region1 = list(thin = 1), region2 = list(thin = 1))
  LD_map <- data.frame(region_id = c("region1", "region2"))
  weights <- list(gene1 = list(wgt = 1))
  msg <- "The names of L do not match with region_data!"

  capture.output({
    # different order
    expect_error(finemap_regions(region_data, LD_map = LD_map, weights = weights,
                                 L = c(region2 = 1, region1 = 2)), msg, fixed = TRUE)
    # no names
    expect_error(finemap_regions(region_data, LD_map = LD_map, weights = weights,
                                 L = c(1, 2)), msg, fixed = TRUE)
    # matching names pass this check, and stop at the next check (missing group_prior)
    region_data$region1$groups <- region_data$region2$groups <- "SNP"
    expect_error(finemap_regions(region_data, LD_map = LD_map, weights = weights,
                                 L = c(region1 = 1, region2 = 2), group_prior = c(other = 0.1)),
                 "Missing group_prior for group: SNP", fixed = TRUE)
  })
})
