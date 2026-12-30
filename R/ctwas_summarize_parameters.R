#' @title Summarizes estimated parameters
#'
#' @param param a list of parameter estimation result from \code{est_param}
#'
#' @param gwas_n the sample size of the GWAS summary statistics.
#'
#' @param enrichment_test Method to test enrichment,
#' "fisher": Fisher's exact test (default),
#' "G": G-test,
#' "z": z-test, using the log enrichment and its standard error.
#'
#' @param alternative indicates the alternative hypothesis and
#' must be one of "greater" (enriched, default), "two.sided", or "less" (depleted).
#'
#' @return a list of summarized parameters
#'
#' @export
#'
summarize_param <- function(param,
                            gwas_n,
                            enrichment_test = c("fisher","G", "z"),
                            alternative = c("greater","two.sided","less")){

  enrichment_test <- match.arg(enrichment_test)
  alternative <- match.arg(alternative)

  # estimated group prior inclusion probabilieis
  group_prior <- param$group_prior

  # estimated group prior variance
  group_prior_var <- param$group_prior_var

  # set group size
  group_size <- param$group_size
  group_size <- group_size[names(group_prior)]

  # compute enrichment, s.e. and p-values
  enrichment_res <- compute_enrichment_test(group_prior = group_prior,
                                            group_size = group_size,
                                            enrichment_test = enrichment_test,
                                            alternative = alternative)
  log_enrichment <- enrichment_res$log_enrichment
  log_enrichment_se <- enrichment_res$se
  enrichment_pval <- enrichment_res$p.value

  # estimated group PVE
  group_pve <- group_prior_var*group_prior*group_size/gwas_n

  # total PVE
  total_pve <- sum(group_pve, na.rm = TRUE)

  # proportion of heritability
  prop_heritability <- group_pve/total_pve

  return(list("group_size" = group_size,
              "group_prior" = group_prior,
              "group_prior_var" = group_prior_var,
              "log_enrichment" = log_enrichment,
              "log_enrichment_se" = log_enrichment_se,
              "enrichment_pval" = enrichment_pval,
              "group_pve" = group_pve,
              "total_pve" = total_pve,
              "prop_heritability" = prop_heritability))
}


#' @title Computes enrichment (log-scale), standard error and p-value
#'
#' @param group_prior a vector of prior inclusion probabilities for different groups.
#'
#' @param group_size a vector of number of variables in different groups.
#'
#' @param enrichment_test Method to test enrichment,
#' "fisher": Fisher's exact test (default),
#' "G": G-test,
#' "z": z-test, using the log enrichment and its standard error.
#'
#' @param alternative indicates the alternative hypothesis and
#' must be one of "greater" (enriched, default), "two.sided", or "less" (depleted).
#'
#' @param include_test_result If TRUE, return the full test results.
#'
#' @details The enrichment is the relative risk of being causal
#' for the variables in a group, compared with SNPs.
#' The p-values are approximate, because the sum of PIPs in each group
#' is used as the number of causal variables
#' (rounded to an integer in Fisher's exact test).
#'
#' @return a list of estimated enrichment (log-scale), S.E. and p-value from
#' the selected test, and the test results if \code{include_test_result = TRUE}.
#'
#' @importFrom AMR g.test
#' @importFrom stats fisher.test
#'
#' @export
#'
compute_enrichment_test <- function(group_prior,
                                    group_size,
                                    enrichment_test = c("fisher","G", "z"),
                                    alternative = c("greater","two.sided","less"),
                                    include_test_result = FALSE){

  enrichment_test <- match.arg(enrichment_test)
  alternative <- match.arg(alternative)

  # compute sum of PIPs for each group
  groups <- names(group_prior)
  group_size <- group_size[groups]
  group_sum_pip <- group_prior * group_size
  names(group_sum_pip) <- groups

  gene_groups <- setdiff(groups, "SNP")

  log_enrichment <- rep(NA, length(gene_groups))
  names(log_enrichment) <- gene_groups
  log_enrichment_se <- rep(NA, length(gene_groups))
  names(log_enrichment_se) <- gene_groups
  enrichment_pval <- rep(NA, length(gene_groups))
  names(enrichment_pval) <- gene_groups

  test_res_list <- list()
  for (group in gene_groups) {
    k0 <- group_size["SNP"]
    k1 <- group_size[group]

    r0 <- group_sum_pip["SNP"]
    r1 <- group_sum_pip[group]

    # enrichment: relative risk estimate in a 2 × 2 contingency table
    log_enrichment[group] <- log((r1/k1) / (r0/k0))

    # standard error: standard error of a relative risk
    log_enrichment_se[group] <- sqrt(1/r1 + 1/r0 - 1/k1 - 1/k0)

    # 2 × 2 contingency table: causal and non-causal variables in each group
    obs <- rbind(c(r1, k1 - r1), c(r0, k0 - r0))
    colnames(obs) <- c("causal", "non_causal")
    rownames(obs) <- c(group, "SNP")

    if (enrichment_test == "G"){
      # evaluate statistical significance of enrichment using G-test
      test_res <- g.test(obs)
      # g.test() is two-sided. Use the signed square root of G in one-sided tests:
      # positive if enriched, negative if depleted
      z <- sign(log_enrichment[group]) * sqrt(as.numeric(test_res$statistic))
      test_res$p.value <- switch(alternative,
                                 "greater" = pnorm(z, lower.tail = FALSE),
                                 "less" = pnorm(z, lower.tail = TRUE),
                                 "two.sided" = test_res$p.value)
      enrichment_pval[group] <- test_res$p.value
    } else if (enrichment_test == "fisher"){
      # evaluate statistical significance of enrichment using Fisher's exact test
      test_res <- fisher.test(round(obs), alternative = alternative)
      enrichment_pval[group] <- test_res$p.value
    } else if (enrichment_test == "z"){
      estimate <- as.numeric(log_enrichment[group])
      se <- as.numeric(log_enrichment_se[group])
      z <- estimate/se
      # keep the sign of z in one-sided tests:
      # positive if enriched, negative if depleted
      p <- switch(alternative,
                  "greater" = pnorm(z, lower.tail = FALSE),
                  "less" = pnorm(z, lower.tail = TRUE),
                  "two.sided" = 2*pnorm(abs(z), lower.tail = FALSE))
      enrichment_pval[group] <- p
      test_res <- list("estimate" = estimate,
                       "se" = se,
                       "z" = z,
                       "p" = p)
    }

    # save test result
    test_res_list[[group]] <- test_res
  }

  if (!include_test_result) {
    test_res_list <- NULL
  }

  return(list("log_enrichment" = log_enrichment,
              "se" = log_enrichment_se,
              "p.value" = enrichment_pval,
              "test_res" = test_res_list))
}
