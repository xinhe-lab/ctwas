test_that("get_region_cor correctly computes correlation matrices", {
  region_id <- "16_71020125_72901251"

  LD_map <- readRDS(system.file("extdata/sample_data", "LDL_example.LD_map.RDS", package = "ctwas"))
  skip_if_no_LD_file(LD_map$LD_file)

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_res.RDS", package = "ctwas"))

  screened_region_data <- ctwas_res$screen_res$screened_region_data

  # test computing the correlation matrices
  regiondata <- extract_region_data(screened_region_data, region_id)
  gids <- regiondata$gid
  sids <- regiondata$sid

  cor_res <- get_region_cor(region_id,
                            sids = sids,
                            gids = gids,
                            LD_map = LD_map,
                            weights = weights)

  R_gene <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_gene.RDS"), package = "ctwas"))
  R_snp_gene <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_snp_gene.RDS"), package = "ctwas"))
  R_snp <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_snp.RDS"), package = "ctwas"))
  expected_cor_res <- list("R_snp" = R_snp,
                           "R_snp_gene" = R_snp_gene,
                           "R_gene" = R_gene)

  expect_equal(cor_res, expected_cor_res)

})

test_that("get_region_cor correctly loads correlation matrices", {
  region_id <- "16_71020125_72901251"
  R_gene <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_gene.RDS"), package = "ctwas"))
  R_snp_gene <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_snp_gene.RDS"), package = "ctwas"))
  R_snp <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_snp.RDS"), package = "ctwas"))
  expected_cor_res <- list("R_snp" = R_snp,
                           "R_snp_gene" = R_snp_gene,
                           "R_gene" = R_gene)

  # test loading the correlation matrices
  cor_dir <- system.file("extdata/sample_data", "cor_matrix", package = "ctwas")
  cor_res <- get_region_cor(region_id, cor_dir = cor_dir)

  expect_equal(cor_res, expected_cor_res)
})


test_that("load_region_cor correctly loads correlation matrices", {

  region_id <- "16_71020125_72901251"
  R_gene <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_gene.RDS"), package = "ctwas"))
  R_snp_gene <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_snp_gene.RDS"), package = "ctwas"))
  R_snp <- readRDS(system.file("extdata/sample_data/cor_matrix", paste0("region.", region_id, ".R_snp.RDS"), package = "ctwas"))
  expected_cor_res <- list("R_snp" = R_snp,
                           "R_snp_gene" = R_snp_gene,
                           "R_gene" = R_gene)

  # test loading the correlation matrices
  cor_dir <- system.file("extdata/sample_data", "cor_matrix", package = "ctwas")
  cor_res <- load_region_cor(region_id, cor_dir = cor_dir)
  expect_equal(cor_res, expected_cor_res)

  R_sg_file <- file.path(cor_dir, paste0("region.", region_id, ".R_snp_gene.RDS"))
  R_g_file <- file.path(cor_dir, paste0("region.", region_id, ".R_gene.RDS"))
  R_s_file <- file.path(cor_dir, paste0("region.", region_id, ".R_snp.RDS"))
  cor_res <- load_region_cor(R_sg_file = R_sg_file,
                             R_g_file = R_g_file,
                             R_s_file = R_s_file)
  expect_equal(cor_res, expected_cor_res)
})

test_that("compute_region_cor matches the direct formula on synthetic data", {
  set.seed(1)
  p <- 30
  LD_sids <- paste0("rs", seq_len(p))
  X <- matrix(rnorm(100 * p), nrow = 100)
  for (j in 2:p) X[, j] <- 0.8 * X[, j - 1] + 0.6 * X[, j]
  R <- cor(X)

  make_weight <- function(snps, values) {
    list(wgt = matrix(values, ncol = 1, dimnames = list(snps, "weight")))
  }
  weights <- list(
    multi = make_weight(c("rs9", "rs2", "rs20"), c(0.5, -1, 0.3)),
    single = make_weight("rs4", -0.7),
    # duplicate SNPs within a gene should be summed
    duplicate = make_weight(c("rs7", "rs7", "rs10"), c(1, 2, 0.5)),
    # SNPs not in the LD matrix should be dropped
    missing_snp = make_weight(c("rs12", "not_in_LD"), c(1, 5)),
    unused = make_weight("rs1", 1)
  )
  gids <- c("single", "multi", "duplicate", "missing_snp")
  # includes a subset of the weight SNPs, not in LD matrix order
  sids <- c("rs15", "rs2", "rs30", "rs7")

  # direct formula, using the full weight matrix
  W <- sapply(weights[gids], function(x) {
    sapply(LD_sids, function(s) sum(x$wgt[rownames(x$wgt) == s, 1]))
  })
  gene_cov <- t(W) %*% R %*% W
  gene_sd <- sqrt(diag(gene_cov))
  expected_R_snp <- R[match(sids, LD_sids), match(sids, LD_sids)]
  dimnames(expected_R_snp) <- list(sids, sids)
  expected_R_snp_gene <- sweep(R %*% W, 2, gene_sd, "/")[match(sids, LD_sids), ]
  dimnames(expected_R_snp_gene) <- list(sids, gids)
  expected_R_gene <- gene_cov / outer(gene_sd, gene_sd)
  dimnames(expected_R_gene) <- list(gids, gids)

  res <- compute_region_cor(sids, gids, R, LD_sids, weights)
  expect_equal(res$R_snp, expected_R_snp)
  expect_equal(res$R_snp_gene, expected_R_snp_gene)
  expect_equal(res$R_gene, expected_R_gene)
  expect_identical(res$R_gene, t(res$R_gene))

  # one gene, and one SNP in total
  res <- compute_region_cor("rs4", "single", R, LD_sids, weights)
  expect_equal(res$R_snp_gene, matrix(-1, dimnames = list("rs4", "single")))
  expect_equal(res$R_gene, matrix(1, dimnames = list("single", "single")))

  # no genes
  res <- compute_region_cor(sids, character(0), R, LD_sids, weights)
  expect_equal(dim(res$R_snp_gene), c(length(sids), 0L))
  expect_equal(dim(res$R_gene), c(0L, 0L))

  # all-zero weights
  weights$single$wgt[] <- 0
  expect_error(
    suppressWarnings(compute_region_cor(sids, gids, R, LD_sids, weights)),
    "R_snp_gene matrix contains missing values"
  )
})
