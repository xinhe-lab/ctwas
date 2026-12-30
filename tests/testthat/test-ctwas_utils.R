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

test_that("mclapply_check allows NULL results unless stop_if_missing = TRUE", {
  skip_on_os("windows")
  f <- function(x) if (x == 2) NULL else x

  # with one core
  expect_identical(mclapply_check(1:4, f, mc.cores = 1), list(1L, NULL, 3L, 4L))
  expect_error(mclapply_check(1:4, f, mc.cores = 1, stop_if_missing = TRUE),
               "'NULL' found in the results")

  # in parallel
  for (preschedule in c(TRUE, FALSE)) {
    # no warnings for NULL returned by the function
    expect_silent(res <- mclapply_check(1:4, f, mc.cores = 2, mc.preschedule = preschedule))
    expect_identical(res, list(1L, NULL, 3L, 4L))
    expect_error(mclapply_check(1:4, f, mc.cores = 2, stop_if_missing = TRUE,
                                mc.preschedule = preschedule),
                 "'NULL' found in the results")
  }
})

test_that("mclapply_check stops if a worker is terminated", {
  skip_on_os("windows")

  # simulate a worker terminated by the system, e.g. out of memory
  main_pid <- Sys.getpid()
  f <- function(x) {
    # never terminate the main R session
    if (x == 2 && Sys.getpid() != main_pid) tools::pskill(Sys.getpid(), tools::SIGKILL)
    x
  }

  # mclapply() also gives a warning when a worker is terminated
  for (preschedule in c(TRUE, FALSE)) {
    expect_error(
      suppressWarnings(mclapply_check(1:4, f, mc.cores = 2, mc.preschedule = preschedule)),
      "returned no result")
  }
})

test_that("mclapply_check stops with the error message if a parallel job fails", {
  skip_on_os("windows")

  fun <- function(i) {
    if (i == 2) stop("job 2 failed")
    data.frame(a = i)
  }

  # mclapply() also gives a warning when a job fails
  for (mc.preschedule in c(TRUE, FALSE)) {
    expect_error(
      suppressWarnings(mclapply_check(1:4, fun, mc.cores = 2, mc.preschedule = mc.preschedule)),
      "job 2 failed")
  }
  expect_error(mclapply_check(1:4, fun, mc.cores = 1), "job 2 failed")

  # same results as with one core if no jobs fail
  expect_equal(mclapply_check(3:6, fun, mc.cores = 2), lapply(3:6, fun))
})

test_that("region IDs do not use scientific notation", {
  # numeric, integer and character positions
  expect_equal(make_region_id(1, c(100000, 1234567), c(1234567, 2e6)),
               c("1_100000_1234567", "1_1234567_2000000"))
  expect_equal(make_region_id(1L, 100000L, 200000L), "1_100000_200000")
  expect_equal(make_region_id("1", "100000", "200000"), "1_100000_200000")

  # region IDs created from region_info
  region_info <- data.frame(chrom = 1, start = c(100000, 200000), stop = c(200000, 300000))
  snp_info <- data.frame(chrom = 1, id = c("rs1", "rs2"), pos = c(150000, 250000), alt = "A", ref = "G")
  res <- create_snp_map(region_info, snp_info)
  expect_equal(res$region_info$region_id, c("1_100000_200000", "1_200000_300000"))
  expect_equal(names(res$snp_map), res$region_info$region_id)

  # region IDs of merged regions
  boundary_genes <- data.frame(chrom = 1, id = "gene1", region_start = 100000, region_stop = 300000,
                               region_id = paste(res$region_info$region_id, collapse = ","), n_regions = 2)
  capture.output(merged_res <- create_merged_snp_map(boundary_genes, res$region_info, res$snp_map))
  expect_equal(merged_res$merged_region_info$region_id, "1_100000_300000")
  expect_equal(names(merged_res$merged_snp_map), "1_100000_300000")
})

test_that("prep_pvar writes the variant file with header to outputdir", {
  tmp_dir <- tempfile("prep_pvar")
  outputdir <- file.path(tmp_dir, "output")
  dir.create(outputdir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE))

  # .pvar file without header
  pgen_file <- file.path(tmp_dir, "chr1.pgen")
  writeLines(c("1\trs1\t100\tA\tG", "1\trs2\t200\tC\tT"), file.path(tmp_dir, "chr1.pvar"))

  pvar_file <- prep_pvar(pgen_file, outputdir = outputdir)
  expect_equal(pvar_file, file.path(outputdir, "chr1.hpvar"))
  expect_equal(list.files(outputdir), "chr1.hpvar")
  expect_equal(readLines(pvar_file, n = 2), c("#CHROM\tID\tPOS\tALT\tREF", "1\trs1\t100\tA\tG"))

  # .pvar file with header is used directly
  pgen_file2 <- file.path(tmp_dir, "chr2.pgen")
  writeLines(c("#CHROM\tID\tPOS\tALT\tREF", "2\trs3\t100\tA\tG"), file.path(tmp_dir, "chr2.pvar"))
  expect_equal(prep_pvar(pgen_file2, outputdir = outputdir), file.path(tmp_dir, "chr2.pvar"))
})
