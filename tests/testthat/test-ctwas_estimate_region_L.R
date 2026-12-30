test_that("estimate_region_L estimates the number of causal signals", {
  set.seed(1)
  n <- 2000
  p <- 30
  sids <- paste0("rs", seq_len(p))

  # simulate genotypes, with LD between neighboring SNPs
  X <- matrix(rnorm(n * p), nrow = n)
  for (j in 2:p) X[, j] <- 0.5 * X[, j - 1] + sqrt(0.75) * X[, j]
  R <- cor(X)

  # save LD matrix and SNP info to temporary files
  LD_file <- tempfile(fileext = ".RDS")
  SNP_file <- tempfile(fileext = ".Rvar")
  on.exit(unlink(c(LD_file, SNP_file)))
  saveRDS(R, LD_file)
  write.table(data.frame(chrom = 1, id = sids, pos = seq_len(p) * 1000, alt = "A", ref = "G"),
              SNP_file, sep = "\t", quote = FALSE, row.names = FALSE)

  # region1 has two causal SNPs, region2 has one
  simulate_region <- function(region_id, causal) {
    y <- rowSums(0.3 * X[, causal, drop = FALSE]) + rnorm(n)
    z <- drop(cor(X, y)) * sqrt(n)
    z_gene <- data.frame(id = "gene1|liver_expression", z = z[15],
                         type = "expression", context = "liver", group = "liver|expression")
    z_snp <- data.frame(id = sids, z = z, type = "SNP", context = "SNP", group = "SNP")
    list(region_id = region_id, thin = 1, gid = z_gene$id, sid = sids,
         z_gene = z_gene, z_snp = z_snp,
         types = c("expression", "SNP"), contexts = c("liver", "SNP"),
         groups = c("liver|expression", "SNP"))
  }
  region_data <- list(region1 = simulate_region("region1", c(5, 25)),
                      region2 = simulate_region("region2", 5))
  LD_map <- data.frame(region_id = names(region_data), LD_file = LD_file, SNP_file = SNP_file)
  weights <- list("gene1|liver_expression" =
                    list(wgt = matrix(1, dimnames = list("rs15", "weight"))))

  capture.output({
    L <- estimate_region_L(region_data, LD_map = LD_map, weights = weights, init_L = 5)
  })

  expect_equal(L, c(region1 = 2, region2 = 1))
})
