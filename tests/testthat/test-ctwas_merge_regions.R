test_that("merge_region_data_noLD works", {

  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))
  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  boundary_genes <- readRDS(system.file("extdata/sample_data", "LDL_example.boundary_genes.RDS", package = "ctwas"))

  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_noLD_res.RDS", package = "ctwas"))
  z_gene <- ctwas_res$z_gene
  region_data <- ctwas_res$region_data

  expected_merge_region_res <- readRDS("LDL_example.merge_region_noLD_res.RDS")

  capture.output({
    merge_region_res <- merge_region_data_noLD(boundary_genes,
                                               region_data,
                                               region_info = region_info,
                                               snp_map = snp_map,
                                               z_snp = z_snp,
                                               z_gene = z_gene,
                                               maxSNP = 20000,
                                               ncore = 1)
  })

  # saveRDS(merge_region_res, "LDL_example.merge_region_noLD_res.RDS")

  expect_equal(merge_region_res, expected_merge_region_res)

})

test_that("merge_region_data works", {

  LD_map <- readRDS(system.file("extdata/sample_data", "LDL_example.LD_map.RDS", package = "ctwas"))
  skip_if_no_LD_file(LD_map$LD_file)

  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))
  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  boundary_genes <- readRDS(system.file("extdata/sample_data", "LDL_example.boundary_genes.RDS", package = "ctwas"))
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_res.RDS", package = "ctwas"))
  z_gene <- ctwas_res$z_gene
  region_data <- ctwas_res$region_data
  group_prior <- ctwas_res$param$group_prior
  group_prior_var <- ctwas_res$param$group_prior_var

  expected_merge_region_res <- readRDS("LDL_example.merge_region_res.RDS")

  capture.output({
    merge_region_res <- merge_region_data(boundary_genes,
                                          region_data,
                                          region_info = region_info,
                                          snp_map = snp_map,
                                          LD_map = LD_map,
                                          z_snp = z_snp,
                                          z_gene = z_gene,
                                          maxSNP = 20000,
                                          ncore = 1)
  })

  # saveRDS(merge_region_res, "LDL_example.merge_region_res.RDS")

  expect_equal(merge_region_res, expected_merge_region_res)

})

test_that("create_merged_snp_map works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  boundary_genes <- readRDS(system.file("extdata/sample_data", "LDL_example.boundary_genes.RDS", package = "ctwas"))
  expected_merge_region_res <- readRDS("LDL_example.merge_region_noLD_res.RDS")

  capture.output({
    res <- create_merged_snp_map(boundary_genes, region_info, snp_map)
    merged_region_info <- res$merged_region_info
    merged_snp_map <- res$merged_snp_map
    merged_region_id_map <- res$merged_region_id_map
  })

  expect_equal(merged_region_info, expected_merge_region_res$merged_region_info)
  expect_equal(merged_snp_map, expected_merge_region_res$merged_snp_map)
  expect_equal(merged_region_id_map, expected_merge_region_res$merged_region_id_map)

})

test_that("create_merged_snp_LD_map works", {

  LD_map <- readRDS(system.file("extdata/sample_data", "LDL_example.LD_map.RDS", package = "ctwas"))
  skip_if_no_LD_file(LD_map$LD_file)

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  boundary_genes <- readRDS(system.file("extdata/sample_data", "LDL_example.boundary_genes.RDS", package = "ctwas"))

  expected_merge_region_res <- readRDS("LDL_example.merge_region_res.RDS")

  capture.output({
    res <- create_merged_snp_LD_map(boundary_genes, region_info, snp_map, LD_map)
    merged_region_info <- res$merged_region_info
    merged_LD_map <- res$merged_LD_map
    merged_snp_map <- res$merged_snp_map
    merged_region_id_map <- res$merged_region_id_map
  })

  expect_equal(merged_region_info, expected_merge_region_res$merged_region_info)
  expect_equal(merged_LD_map, expected_merge_region_res$merged_LD_map)
  expect_equal(merged_snp_map, expected_merge_region_res$merged_snp_map)
  expect_equal(merged_region_id_map, expected_merge_region_res$merged_region_id_map)

})


test_that("create_merged_snp_map with combined boundary genes works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  z_gene <- readRDS(system.file("extdata/sample_data", "LDL_example.z_gene.RDS", package = "ctwas"))
  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  mapping_table <- readRDS(system.file("extdata/sample_data", "mapping_table.RDS", package = "ctwas"))

  capture.output({
    boundary_genes1 <- get_boundary_genes(region_info,
                                          weights,
                                          gene_ids = z_gene$id,
                                          mapping_table = mapping_table,
                                          show_mapping = TRUE,
                                          ncore = 1)

    res1 <- create_merged_snp_map(boundary_genes1, region_info, snp_map)

    boundary_genes2 <- get_boundary_genes(region_info,
                                          weights,
                                          gene_ids = z_gene$id,
                                          mapping_table = mapping_table,
                                          show_mapping = FALSE,
                                          ncore = 1)

    res2 <- create_merged_snp_map(boundary_genes2, region_info, snp_map)

  })

  expect_equal(res1, res2)

})


test_that("label_overlapping_regions works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  z_gene <- readRDS(system.file("extdata/sample_data", "LDL_example.z_gene.RDS", package = "ctwas"))
  boundary_genes <- readRDS(system.file("extdata/sample_data", "LDL_example.boundary_genes.RDS", package = "ctwas"))

  expected_labeled_boundary_genes <- readRDS("LDL_example.labeled_boundary_genes.RDS")

  capture.output({
    boundary_genes <- get_boundary_genes(region_info,
                                         weights,
                                         gene_ids = z_gene$id,
                                         ncore = 1)
    labeled_boundary_genes <- label_overlapping_regions(boundary_genes)
  })
  # saveRDS(labeled_boundary_genes, "LDL_example.labeled_boundary_genes.RDS")
  expect_equal(labeled_boundary_genes, expected_labeled_boundary_genes)

})


test_that("label_overlapping_regions merges all overlapping regions", {
  # regions of B are within the regions of A,
  # C overlaps with A but not B, D does not overlap with the others,
  # E is on a different chromosome, F is not a boundary gene
  boundary_genes <- data.frame(
    id = c("D", "C", "A", "B", "E", "F"),
    chrom = c(1, 1, 1, 1, 2, 1),
    region_start = c(50, 30, 0, 10, 0, 0),
    region_stop = c(70, 50, 40, 30, 20, 10),
    region_id = c("r6,r7", "r4,r5", "r1,r2,r3,r4", "r2,r3", "s1,s2", "r1"),
    n_regions = c(2, 2, 4, 2, 2, 1))

  res <- label_overlapping_regions(boundary_genes)

  expect_equal(res$id, c("A", "B", "C", "D", "E"))
  expect_equal(res$merge_label, c("1:1", "1:1", "1:1", "1:2", "2:1"))

  # one boundary gene
  res <- label_overlapping_regions(boundary_genes[3, ])
  expect_equal(res$merge_label, "1:1")
})
