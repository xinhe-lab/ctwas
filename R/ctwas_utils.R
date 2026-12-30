
#' @title Read GWAS summary statistics
#'
#' @param gwas A data frame of GWAS summary statistics.
#'
#' @param id Column name of the variant IDs.
#'
#' @param A1 Column name of the alternative alleles.
#'
#' @param A2 Column name of the reference alleles.
#'
#' @param z Column name of z-scores.
#'
#' @param beta Column name of effect sizes.
#' If z is not available, compute z from beta and se.
#'
#' @param se Column name of the standard errors.
#'
#' @return A data frame of processed GWAS summary statistics.
#'
#' @export
read_gwas <- function(gwas,
                      id = 'rsid',
                      A1 = 'ALT',
                      A2 = 'REF',
                      z = 'Z',
                      beta = 'ES',
                      se = 'SE'){

  # Extract relevant columns
  gwas <- as.data.frame(gwas)
  z_snp <- data.frame(id = gwas[,id], A1 = gwas[, A1], A2 = gwas[,A2])

  # Convert alleles to upper case
  z_snp$A1 <- toupper(z_snp$A1)
  z_snp$A2 <- toupper(z_snp$A2)

  if (z %in% colnames(gwas)){
    z_snp$z <- gwas[,z]
  } else {
    z_snp$z <- gwas[,beta]/gwas[,se]
    z_snp <- z_snp[!is.na(z_snp$z),]
  }

  z_snp <- z_snp[,c("id", "A1", "A2", "z")]

  return(z_snp)
}

#' @title Read a single SNP info file as a data frame
#'
#' @param file SNP info file name.
#'
#' @param snpinfo_loader_fun a user defined function to load SNP information file,
#' if SNP information files are not in standard cTWAS reference format.
#'
#' @importFrom data.table fread
#'
#' @return a data frame of SNP info
#'
#' @export
read_snp_info_file <- function (file,
                                snpinfo_loader_fun = NULL){

  if (!is.null(snpinfo_loader_fun)){
    snp_info <- snpinfo_loader_fun(file)
  } else {
    snp_info <- fread(file, header = TRUE)
  }
  snp_info <- unique(as.data.frame(snp_info))

  target_header <- c("chrom", "id", "pos", "alt", "ref")
  if (!all(target_header %in% colnames(snp_info))){
    stop("The SNP file needs to contain the following columns: ",
         paste(target_header, collapse = " "))
  }
  return(snp_info)
}

#' @title Read multiple single SNP info files as a data frame
#'
#' @param files a vector of file names for SNP info in all regions
#'
#' @param snpinfo_loader_fun a user defined function to load SNP information file,
#' if SNP information files are not in standard cTWAS reference format.
#'
#' @importFrom data.table fread
#'
#' @return a data frame of SNP info from all files
#'
#' @export
read_snp_info_files <- function (files,
                                 snpinfo_loader_fun = NULL){
  if (!is.null(snpinfo_loader_fun)){
    snp_info <- do.call(rbind, lapply(files, snpinfo_loader_fun))
  } else {
    snp_info <- do.call(rbind, lapply(files, read_snp_info_file))
  }
  snp_info <- unique(as.data.frame(snp_info))

  target_header <- c("chrom", "id", "pos", "alt", "ref")
  if (!all(target_header %in% colnames(snp_info))){
    stop("The SNP file needs to contain the following columns: ",
         paste(target_header, collapse = " "))
  }
  return(snp_info)
}

#' @title Load LD matrix
#'
#' @param file LD matrix file name.
#'
#' @param format file format for LD matrix. If "custom", use a user defined
#' \code{LD_loader_fun()} function to load LD matrix.
#'
#' @param LD_loader_fun a user defined function to load LD matrix
#'
#' @importFrom utils read.csv
#' @importFrom Matrix readMM
#' @importFrom data.table fread
#' @importFrom tools file_ext
#'
#' @export
#'
load_LD <- function (file,
                     format = c("rds", "rdata", "mtx", "csv", "txt", "custom"),
                     LD_loader_fun = NULL) {

  format <- match.arg(format)

  if (format == "rds"){
    R <- readRDS(file)
  } else if (format == "rdata"){
    R <- get(load(file))
  } else if (format == "mtx"){
    R <- readMM(file)
  } else if (format %in% c("txt", "csv")){
    R <- fread(file)
  } else if (format == "custom") {
    # use LD_loader_fun() function to load LD matrix
    R <- LD_loader_fun(file)
  }

  return(as.matrix(R))
}

# Combines LD matrices (e.g. from multiple LD files) into a block diagonal matrix
combine_LD_blocks <- function(R_list) {
  n_snps <- vapply(R_list, nrow, integer(1))

  # preallocate and fill in blocks
  R <- matrix(0, nrow = sum(n_snps), ncol = sum(n_snps))
  offset <- 0
  for (i in seq_along(R_list)) {
    idx <- offset + seq_len(n_snps[i])
    R[idx, idx] <- R_list[[i]]
    offset <- offset + n_snps[i]
  }

  return(R)
}

# Combines gene-gene, SNP-gene and SNP-SNP correlation matrices of a region
# into one matrix, genes first then SNPs:
#   R_gene      t(R_snp_gene)
#   R_snp_gene  R_snp
combine_region_cor <- function(R_gene, R_snp_gene, R_snp) {
  n_gene <- nrow(R_gene)
  n_snp <- nrow(R_snp)
  gidx <- seq_len(n_gene)
  sidx <- n_gene + seq_len(n_snp)

  # preallocate and fill in blocks, to avoid extra copies of the full matrix
  R <- matrix(0, nrow = n_gene + n_snp, ncol = n_gene + n_snp)
  R[gidx, gidx] <- R_gene
  R[sidx, gidx] <- R_snp_gene
  R[gidx, sidx] <- t(R_snp_gene)
  R[sidx, sidx] <- R_snp

  ids <- c(rownames(R_gene), rownames(R_snp))
  dimnames(R) <- list(ids, ids)

  return(R)
}

# Prepare .pvar file
#
# @param pgenf pgen file
# .pvar file format: https://www.cog-genomics.org/plink/2.0/formats#pvar
#
# @param outputdir a string, the directory to store output
#
# @return corresponding pvar file
#
#' @importFrom utils read.table
#' @importFrom data.table fread fwrite
#' @importFrom tools file_ext file_path_sans_ext
prep_pvar <- function(pgenf, outputdir = getwd()){

  if (file_ext(pgenf) == "pgen"){
    pvarf <- paste0(file_path_sans_ext(pgenf), ".pvar")
    pvarf2 <-  file.path(outputdir, paste0(basename(file_path_sans_ext(pgenf)), ".hpvar"))

    # pgenlib can't read pvar without header, check if header present
    firstl <- read.table(file = pvarf, header = F, comment.char = '',
                         nrows = 1, stringsAsFactors = F)

    if (substr(firstl[1,1],1,1) == '#') {
      pvarfout <- pvarf
    } else {
      pvarfout <- pvarf2

      if (!file.exists(pvarf2)) {
        pvar <- fread(pvarf, header = F)

        if (ncol(pvar) == 6) {
          colnames(pvar) <- c('#CHROM', 'ID', 'CM', 'POS', 'ALT', 'REF')
        } else if (ncol(pvar) == 5){
          colnames(pvar) <- c('#CHROM', 'ID', 'POS', 'ALT', 'REF')
        } else {
          stop(".pvar file has incorrect format")
        }

        fwrite(pvar, file = pvarf2 , sep="\t", quote = F)
      }
    }

  } else if (file_ext(pgenf) == "bed"){
    # .bim file has no header
    pvarf <- paste0(file_path_sans_ext(pgenf), ".bim")
    pvarf2 <-  file.path(outputdir, paste0(basename(file_path_sans_ext(pgenf)), ".hbim"))

    if (!file.exists(pvarf2)){
      pvar <- fread(pvarf, header = F)
      colnames(pvar) <- c('#CHROM', 'ID', 'CM', 'POS', 'ALT', 'REF')
      fwrite(pvar, file = pvarf2 , sep="\t", quote = F)
    }
    pvarfout <- pvarf2
  } else {
    stop("Unrecognized genotype input format")
  }

  return(pvarfout)
}

# Read .pgen file into R
#
# @param pgenf .pgen file or .bed file
# @param pvarf .pvar file or .bim file with have proper
#  header.  Matching `pgenf`.
# @return  A matrix of allele count for each variant (columns) in each sample
#  (rows). ALT allele in pvar file is counted (A1 allele in .bim file is the ALT
#   allele).
#
#' @importFrom data.table fread
#' @importFrom tools file_ext file_path_sans_ext
prep_pgen <- function(pgenf, pvarf){

  pvar <- pgenlibr::NewPvar(pvarf)

  if (file_ext(pgenf) == "pgen"){
    pgen <- pgenlibr::NewPgen(pgenf, pvar = pvar)

  } else if (file_ext(pgenf) == "bed"){
    famf <- paste0(file_path_sans_ext(pgenf), ".fam")
    fam <- fread(famf, header = F)
    raw_s_ct <- nrow(fam)
    pgen <- pgenlibr::NewPgen(pgenf, pvar = pvar, raw_sample_ct = raw_s_ct)

  } else{
    stop("unrecognized input")
  }

  return(pgen)
}

# Read pgen file into R
# @param pgen .pgen file or .bed file
# @param variantidx variant index. If NULL, all variants will be extracted.
# @return A matrix, columns are allele count for each SNP, rows are
#  for each sample.
read_pgen <- function(pgen, variantidx = NULL, meanimpute = F ){
  if (is.null(variantidx)){
    variantidx <- 1: pgenlibr::GetVariantCt(pgen)}

  pgenlibr::ReadList(pgen,
                     variant_subset = variantidx,
                     meanimpute = meanimpute)
}


# Read .pvar file into R
# @param pvarf .pvar file with proper format: https://www.cog-genomics.org/plink/2.0/formats#pvar
#
# @return A data.table. variant info
#' @importFrom data.table fread
#' @importFrom dplyr rename
read_pvar <- function(pvarf){
  pvar <- fread(pvarf, skip = "#CHROM")
  pvar <- rename(pvar, "chrom" = "#CHROM", "pos" = "POS",
                 "alt" = "ALT", "ref" = "REF", "id" = "ID")
  pvar <- pvar[, c("chrom", "id", "pos", "alt", "ref")]
  return(pvar)
}

# Read .bim file into R
# @param bimf .bim file with proper format: https://www.cog-genomics.org/plink/2.0/formats#bim
#
# @return A data.table. variant info
#' @importFrom data.table fread
read_bim <- function(bimf) {
  bim <- fread(bimf)
  colnames(bim) <- c("chrom", "id", "cm", "pos", "alt", "ref")
  return(bim)
}

# Read variant information from .pvar or .bim file into R
# @param var_info_file .pvar or .bim file with proper format:
# .pvar: https://www.cog-genomics.org/plink/2.0/formats#pvar
# .bim: https://www.cog-genomics.org/plink/2.0/formats#bim
#
# @return A data.table. variant info
#' @importFrom tools file_ext
read_var_info <- function(var_info_file){
  if (file_ext(var_info_file) == "pvar"){
    var_info <- read_pvar(var_info_file)
  } else if (file_ext(var_info_file) == "bim"){
    var_info <- read_bim(var_info_file)
  } else{
    stop("unrecognized input")
  }
  return(var_info)
}


#' @title Convert variant IDs from Open GWAS format or PredictDB weight format
# to UKB reference variant format.
#'
#' @param varIDs a vector of variant IDs from Open GWAS format
#' ("chr_pos_ref_alt") or PredictDB weight format
#' (“chr_pos_ref_alt_build” or “chr:pos_ref_alt_build”)
#'
#' @param ref_format variant ID format in the LD reference.
#'
#' @return a vector of variant IDs in the format of the LD reference.
#'
#' @export
#'
convert_to_ukb_varIDs <- function(varIDs, ref_format = "%s:%s_%s_%s"){

  varID_list <- strsplit(varIDs, split = "_|:")
  new_varIDs <- unlist(lapply(varID_list, function(x){
    if (length(x) >= 4) {
      sprintf(ref_format, x[1], x[2], x[3], x[4])
    } else {
      x
    }
  }))

  return(new_varIDs)
}


#' @title Check the numbers of SNPs in snp_map, z_snp and weights
#'
#' @param snp_map a list of data frames with SNP-to-region map for the reference.
#'
#' @param z_snp A data frame with columns: "id", "z", giving the z-scores for SNPs.
#'
#' @param weights a list of pre-processed prediction weights.
#'
#' @return a list of numbers of SNPs in snp_map, z_snp and weights
#'
#' @importFrom logging addHandler loginfo logwarn writeToFile
#' @importFrom data.table rbindlist
#'
#' @export
check_n_snps <- function(snp_map, z_snp, weights){

  if (!inherits(snp_map,"list"))
    stop("'snp_map' should be a list.")

  if (anyNA(z_snp))
    stop("z_snp contains missing values!")

  if (!inherits(weights,"list"))
    stop("'weights' should be a list object.")

  if (any(sapply(weights, is.null)))
    stop("weights contain NULL, remove empty weights!")

  # count the number of SNPs in snp_map
  # combine snp_map into a data frame of snp_info
  snp_info <- as.data.frame(rbindlist(snp_map, idcol = "region_id"))
  n_snps_snp_map <- nrow(snp_info)
  loginfo("Number of SNPs in snp_map: %d", n_snps_snp_map)

  # count the number of SNPs in z_snp
  n_snps_gwas <- length(unique(z_snp$id))
  loginfo("Number of SNPs in GWAS (z_snp$id): %d", n_snps_gwas)

  if (any(!z_snp$id %in% snp_info$id)){
    logwarn("Not all SNPs in GWAS (z_snp$id) are in snp_map!")
  }

  # count the number of SNPs in weights
  n_wgt <- sapply(weights, "[[", "n_wgt")
  loginfo("Average number of SNPs in weights per molecular trait: %.2f", mean(n_wgt))

  # count by chromosome, avoid memory issues when there are too many SNPs in weights
  weights_chrs <- sapply(weights, "[[", "chrom")
  n_snps_weights <- 0
  for(chr in unique(weights_chrs)){
    weights_chr <- weights[which(weights_chrs == chr)]
    snps_in_weights_chr <- unique(unlist(lapply(weights_chr, function(x){rownames(x[["wgt"]])})))
    if (any(!snps_in_weights_chr %in% z_snp$id)){
      stop("Not all SNPs in weights are in z_snp!")
    }
    n_snps_weights_chr <- length(snps_in_weights_chr)
    n_snps_weights <- n_snps_weights + n_snps_weights_chr
  }
  loginfo("Total number of SNPs in weights: %d", n_snps_weights)

  frac_snps_in_weights <- n_snps_weights/n_snps_gwas

  if (frac_snps_in_weights == 1)
    stop("Error: all GWAS SNPs (z_snp$id) are in weights! ")

  if (frac_snps_in_weights > 0.5){
    logwarn("%.2f%% GWAS SNPs (z_snp$id) are in weights!", frac_snps_in_weights*100)
  } else {
    loginfo("%.2f%% GWAS SNPs (z_snp$id) are in weights.", frac_snps_in_weights*100)
  }

  return(list("n_snps_snp_map" = n_snps_snp_map,
              "n_snps_gwas" = n_snps_gwas,
              "n_snps_weights" = n_snps_weights))
}


# Create region IDs: chrom_start_stop
# "%.0f" avoids scientific notation, e.g. 100000 instead of 1e+05
make_region_id <- function(chrom, start, stop) {
  sprintf("%s_%.0f_%.0f", chrom, as.numeric(start), as.numeric(stop))
}


# Run mclapply and check the results.
# Stops if any jobs failed, or if any workers did not return a result
# (e.g. terminated because of insufficient memory).
# stop_if_missing:
#   FALSE (default): allow FUN to return NULL.
#   TRUE: also stop if FUN returned NULL for any jobs.
# mc.preschedule:
#   TRUE (default): assign jobs to cores in advance, best for many quick jobs.
#     Used in EM (fit_EM), region screening, and most other steps.
#   FALSE: start a new process for each job when a core is free. This balances
#     slow jobs with uneven running times better, but adds overhead for each job.
#     Used in fine-mapping with LD (finemap_regions),
#     and LD mismatch diagnosis (diagnose_LD_mismatch_susie).
#' @importFrom parallel mclapply
mclapply_check <- function(X, FUN, mc.cores = 1, stop_if_missing = FALSE,
                           mc.preschedule = TRUE){
  if (length(X) <= 1 || mc.cores == 1) {
    res <- lapply(X, FUN)
  } else {
    # wrap results in lists, to tell a NULL returned by FUN
    # from a worker that did not return a result
    res <- mclapply(X, function(x) list(value = FUN(x)),
                    mc.cores = mc.cores, mc.preschedule = mc.preschedule)

    # stop if any jobs failed, as when running with one core
    failed <- vapply(res, inherits, logical(1), what = "try-error")
    if (any(failed)) {
      stop(sprintf("%d of %d parallel jobs failed. First error: %s",
                   sum(failed), length(res),
                   trimws(as.character(res[[which(failed)[1]]]))))
    }

    # stop if any workers did not return a result, e.g. out of memory
    no_result <- vapply(res, is.null, logical(1))
    if (any(no_result)) {
      stop(sprintf("%d of %d parallel jobs returned no result. Try more memory or ncore = 1.",
                   sum(no_result), length(res)))
    }

    # unwrap results
    res <- lapply(res, "[[", "value")
  }

  # check for NULL returned by FUN
  if (stop_if_missing && any(vapply(res, is.null, logical(1)))) {
    stop("'NULL' found in the results!")
  }

  return(res)
}
