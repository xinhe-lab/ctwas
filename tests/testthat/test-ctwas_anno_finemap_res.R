test_that("anno_finemap_res works", {

  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_res.RDS", package = "ctwas"))
  finemap_res <- ctwas_res$finemap_res
  gene_annot <- readRDS(system.file("extdata/sample_data", "LDL_example.gene_annot.RDS", package = "ctwas"))
  colnames(gene_annot)[colnames(gene_annot) == "gene_id"] <- "molecular_id"

  expected_annotated_finemap_res <- readRDS("LDL_example.annotated_finemap_res.RDS")

  capture.output({
    finemap_res$molecular_id <- get_molecular_ids(finemap_res)
    annotated_finemap_res <- anno_finemap_res(finemap_res,
                                              snp_map = snp_map,
                                              mapping_table = gene_annot,
                                              add_gene_annot = TRUE,
                                              map_by = "molecular_id",
                                              drop_unmapped = TRUE,
                                              add_position = TRUE,
                                              use_gene_pos = "mid")
  })

  # saveRDS(annotated_finemap_res, "LDL_example.annotated_finemap_res.RDS")

  expect_equal(annotated_finemap_res$gene_name, expected_annotated_finemap_res$gene_name)
  expect_equal(annotated_finemap_res$gene_type, expected_annotated_finemap_res$gene_type)
  expect_equal(annotated_finemap_res$pos, expected_annotated_finemap_res$pos)

})

test_that("anno_susie_alpha_res works", {

  snp_map <- readRDS(system.file("extdata/sample_data", "LDL_example.snp_map.RDS", package = "ctwas"))
  ctwas_res <- readRDS(system.file("extdata/sample_data", "LDL_example.ctwas_sumstats_res.RDS", package = "ctwas"))
  finemap_res <- ctwas_res$finemap_res
  susie_alpha_res <- ctwas_res$susie_alpha_res
  gene_annot <- readRDS(system.file("extdata/sample_data", "LDL_example.gene_annot.RDS", package = "ctwas"))
  colnames(gene_annot)[colnames(gene_annot) == "gene_id"] <- "molecular_id"

  expected_annotated_susie_alpha_res <- readRDS("LDL_example.annotated_susie_alpha_res.RDS")

  capture.output({
    susie_alpha_res$molecular_id <- get_molecular_ids(susie_alpha_res)
    annotated_susie_alpha_res <- anno_susie_alpha_res(susie_alpha_res,
                                                      mapping_table = gene_annot,
                                                      map_by = "molecular_id",
                                                      drop_unmapped = TRUE)
  })
  # saveRDS(annotated_susie_alpha_res, "LDL_example.annotated_susie_alpha_res.RDS")

  expect_equal(annotated_susie_alpha_res$id, expected_annotated_susie_alpha_res$id)
  expect_equal(annotated_susie_alpha_res$gene_name, expected_annotated_susie_alpha_res$gene_name)

})



test_that("get_gene_annot_from_ens_db works", {
  skip_if_not_installed("EnsDb.Hsapiens.v86")
  ens_db <- EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86

  # with version numbers, a duplicated ID, a missing value and an unknown ID
  gene_ids <- c("ENSG00000169174.10", "ENSG00000130164.13", "ENSG00000169174.10",
                NA, "ENSG99999999999.1")

  capture.output({
    gene_annot <- get_gene_annot_from_ens_db(ens_db, gene_ids)
  })

  expect_equal(colnames(gene_annot),
               c("gene_id", "gene_name", "gene_type", "chrom", "start", "end"))
  # keeps the original IDs and their order
  expect_equal(gene_annot$gene_id, c("ENSG00000169174.10", "ENSG00000130164.13"))
  expect_equal(gene_annot$gene_name, c("PCSK9", "LDLR"))
  expect_equal(gene_annot$gene_type, c("protein_coding", "protein_coding"))
  expect_equal(as.character(gene_annot$chrom), c("1", "19"))
  expect_true(all(gene_annot$start < gene_annot$end))

  # same annotations without version numbers
  gene_annot2 <- get_gene_annot_from_ens_db(ens_db, c("ENSG00000169174", "ENSG00000130164"))
  expect_equal(gene_annot2$gene_id, c("ENSG00000169174", "ENSG00000130164"))
  expect_equal(gene_annot2[, -1], gene_annot[, -1])
})
