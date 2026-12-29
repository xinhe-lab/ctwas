test_that("combine_region_cor combines correlation matrices with genes first", {
  set.seed(1)
  gids <- paste0("gene", 1:3)
  sids <- paste0("rs", 1:5)
  ids <- c(gids, sids)
  R <- cor(matrix(rnorm(20 * 8), ncol = 8, dimnames = list(NULL, ids)))

  expect_identical(
    combine_region_cor(R[gids, gids], R[sids, gids], R[sids, sids]), R)

  # one gene
  ids1 <- c("gene1", sids)
  expect_identical(
    combine_region_cor(R["gene1", "gene1", drop = FALSE],
                       R[sids, "gene1", drop = FALSE],
                       R[sids, sids]), R[ids1, ids1])

  # no genes, using the output of compute_region_cor()
  cor_res <- compute_region_cor(sids, character(0), unname(R[sids, sids]), sids, list())
  expect_identical(
    combine_region_cor(cor_res$R_gene, cor_res$R_snp_gene, cor_res$R_snp), R[sids, sids])
})

test_that("combine_LD_blocks combines LD matrices into a block diagonal matrix", {
  set.seed(1)
  # blocks with different sizes, including a single SNP
  R_list <- lapply(c(3, 1, 4), function(p) cor(matrix(rnorm(10 * p), ncol = p)))

  R <- combine_LD_blocks(R_list)

  expect_equal(dim(R), c(8L, 8L))
  expect_identical(R[1:3, 1:3], R_list[[1]])
  expect_identical(R[4, 4], R_list[[2]][1, 1])
  expect_identical(R[5:8, 5:8], R_list[[3]])
  # SNPs in different blocks have zero correlation
  block <- rep(1:3, c(3, 1, 4))
  expect_true(all(R[outer(block, block, "!=")] == 0))
  expect_identical(R, as.matrix(Matrix::bdiag(R_list)))
})

test_that("mclapply_check returns results in order", {
  skip_on_os("windows")
  X <- c(a = 3, b = 1, c = 2, d = 5, e = 4)
  # later jobs finish first
  f <- function(x) { Sys.sleep(0.02 * x); x^2 }
  expected <- lapply(X, f)

  expect_identical(mclapply_check(X, f, mc.cores = 1), expected)
  expect_identical(mclapply_check(X, f, mc.cores = 2), expected)
  expect_identical(mclapply_check(X, f, mc.cores = 2, mc.preschedule = FALSE), expected)
})

test_that("mclapply_check stops if results are missing", {
  skip_on_os("windows")
  f <- function(x) if (x == 2) NULL else x

  for (preschedule in c(TRUE, FALSE)) {
    expect_error(mclapply_check(1:4, f, mc.cores = 2, stop_if_missing = TRUE,
                                mc.preschedule = preschedule),
                 "'NULL' found in mclapply output")
  }
})
