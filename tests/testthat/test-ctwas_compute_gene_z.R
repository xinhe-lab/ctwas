test_that("compute_gene_z works", {

  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  z_snp <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.z_snp.RDS", package = "ctwas"))
  precomputed_z_gene <- readRDS(system.file("extdata/sample_data", "LDL_example.z_gene.RDS", package = "ctwas"))

  capture.output({
    z_gene <- compute_gene_z(z_snp, weights, ncore = 2)
  })

  expect_equal(z_gene, precomputed_z_gene)

})

test_that("get_gene_info works", {

  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  expected_gene_info <- readRDS(system.file("extdata/sample_data", "LDL_example.gene_info.RDS", package = "ctwas"))

  capture.output({
    gene_info <- get_gene_info(weights)
  })

  # saveRDS(gene_info, "inst/extdata/sample_data/LDL_example.gene_info.RDS")

  expect_equal(gene_info, expected_gene_info)

})

test_that("get_boundary_genes works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  z_gene <- readRDS(system.file("extdata/sample_data", "LDL_example.z_gene.RDS", package = "ctwas"))
  expected_boundary_genes <- readRDS(system.file("extdata/sample_data", "LDL_example.boundary_genes.RDS", package = "ctwas"))

  capture.output({
    boundary_genes <- get_boundary_genes(region_info,
                                         weights,
                                         gene_ids = z_gene$id,
                                         ncore = 2)
  })

  # saveRDS(boundary_genes, "inst/extdata/sample_data/LDL_example.boundary_genes.RDS")

  expect_equal(boundary_genes, expected_boundary_genes)

})

test_that("get_boundary_genes with mapping_table works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  z_gene <- readRDS(system.file("extdata/sample_data", "LDL_example.z_gene.RDS", package = "ctwas"))
  mapping_table <- readRDS(system.file("extdata/sample_data", "mapping_table.RDS", package = "ctwas"))
  expected_boundary_genes <- readRDS(system.file("extdata/sample_data", "LDL_example.combined_boundary_genes.RDS", package = "ctwas"))

  capture.output({
    boundary_genes <- get_boundary_genes(region_info,
                                         weights,
                                         gene_ids = z_gene$id,
                                         mapping_table = mapping_table,
                                         show_mapping = TRUE,
                                         ncore = 2)
  })

  # saveRDS(boundary_genes, "inst/extdata/sample_data/LDL_example.combined_boundary_genes.RDS")

  expect_equal(boundary_genes, expected_boundary_genes)

})


test_that("select_boundary_genes works", {

  region_info <- readRDS(system.file("extdata/sample_data", "LDL_example.region_info.RDS", package = "ctwas"))
  weights <- readRDS(system.file("extdata/sample_data", "LDL_example.preprocessed.weights.RDS", package = "ctwas"))
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_res.RDS", package = "ctwas"))
  z_gene <- ctwas_res$z_gene
  finemap_res <- ctwas_res$finemap_res
  susie_alpha_res <- ctwas_res$susie_alpha_res

  combined_pip_res <- readRDS("LDL_example.combined_pip_res.RDS")
  combined_pip_res <- combined_pip_res$by_context
  mapping_table <- readRDS(system.file("extdata/sample_data", "mapping_table.RDS", package = "ctwas"))

  expected_postprocess_region_merging_res <- readRDS("LDL_example.postprocess_region_merging_res.RDS")

  capture.output({
    res <- select_boundary_genes(region_info,
                                 weights,
                                 gene_ids = z_gene$id,
                                 finemap_res = finemap_res,
                                 susie_alpha_res = susie_alpha_res,
                                 combine_PIPs = TRUE,
                                 mapping_table = mapping_table,
                                 pip_thresh = 0.5,
                                 filter_cs = TRUE,
                                 ncore = 1)
    boundary_genes <- res$boundary_genes
    selected_boundary_genes <- res$selected_boundary_genes
  })

  expect_equal(boundary_genes, expected_postprocess_region_merging_res$boundary_genes)
  expect_equal(selected_boundary_genes, expected_postprocess_region_merging_res$selected_boundary_genes)

})

test_that("compute_gene_z removes genes with missing or infinite z-scores", {

  z_snp <- data.frame(id = c("rs1", "rs2"), A1 = "A", A2 = "G", z = c(3, 1))

  # genes with the same weights and different LD between the two SNPs
  make_weight <- function(R_wgt) {
    list(wgt = matrix(c(1, -1), dimnames = list(c("rs1", "rs2"), "weight")),
         R_wgt = R_wgt, type = "expression", context = "liver")
  }
  weights <- list(valid = make_weight(diag(2)),
                  missing_LD = make_weight(matrix(c(1, NA, NA, 1), 2)),
                  negative_variance = make_weight(matrix(c(1, 1.1, 1.1, 1), 2)),
                  zero_variance = make_weight(matrix(1, 2, 2)))

  # sqrt() warns about the negative variance
  capture.output(z_gene <- suppressWarnings(compute_gene_z(z_snp, weights)))

  expect_equal(z_gene$id, "valid")
  expect_equal(z_gene$z, (3 - 1) / sqrt(2))
})

test_that("get_boundary_genes does not combine molecular traits without gene names", {
  region_info <- data.frame(chrom = 1, start = c(1, 1000, 2000), stop = c(1000, 2000, 3000),
                            region_id = c("r1", "r2", "r3"))
  make_weight <- function(molecular_id, p0, p1) {
    list(chrom = 1, p0 = p0, p1 = p1, molecular_id = molecular_id, wgt = 1,
         type = "type", context = "context", weight_name = "context|type")
  }
  # A and B are within a region, C and D cross region boundaries
  weights <- list("A|context_type" = make_weight("A", 100, 200),
                  "B|context_type" = make_weight("B", 2500, 2600),
                  "C|context_type" = make_weight("C", 900, 1100),
                  "D|context_type" = make_weight("D", 1900, 2100))

  capture.output({
    # only C is mapped to a gene
    res <- get_boundary_genes(region_info, weights,
                              mapping_table = data.frame(molecular_id = "C", gene_name = "geneC"))
    # no molecular traits are mapped to genes
    expect_no_warning(
      unmapped_res <- get_boundary_genes(region_info, weights,
                                         mapping_table = data.frame(molecular_id = "E", gene_name = "geneE")))
  })

  # D is not mapped to a gene, but is still a boundary gene
  expect_equal(res$id, c("C|context_type", "D|context_type"))
  expect_equal(res$region_id, c("r1,r2", "r2,r3"))
  expect_equal(unmapped_res$id, c("C|context_type", "D|context_type"))
})

test_that("map_gene_regions works when there are no genes in the regions", {
  # regions are on chr2, and the gene is on chr1
  region_info <- data.frame(chrom = 2, start = c(1, 1000), stop = c(1000, 2000),
                            region_id = c("r1", "r2"))
  weights <- list("A|context_type" = list(chrom = 1, p0 = 900, p1 = 1100, molecular_id = "A", wgt = 1,
                                          type = "type", context = "context", weight_name = "context|type"))
  gene_info <- get_gene_info(weights)

  capture.output({
    res <- map_gene_regions(gene_info, region_info)
    # same columns as when there are genes in the regions
    region_info_chr1 <- transform(region_info, chrom = 1)
    res_chr1 <- map_gene_regions(gene_info, region_info_chr1)
    boundary_genes <- get_boundary_genes(region_info, weights)
    mapped_boundary_genes <- get_boundary_genes(region_info, weights,
                                                mapping_table = data.frame(molecular_id = "A", gene_name = "geneA"))
  })

  expect_equal(nrow(res), 0)
  expect_equal(colnames(res), colnames(res_chr1))
  expect_equal(sapply(res, class), sapply(res_chr1, class))
  expect_equal(res_chr1$region_id, "r1,r2")
  expect_equal(nrow(boundary_genes), 0)
  expect_equal(nrow(mapped_boundary_genes), 0)
})
