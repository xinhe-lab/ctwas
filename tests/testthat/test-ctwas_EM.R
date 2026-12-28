# simulate region_data with two contexts and two types
simulate_EM_region_data <- function(n_regions = 6, n_snps = 40) {
  gene_info <- data.frame(context = c("liver", "liver", "adipose", "adipose"),
                          type = c("expression", "splicing", "expression", "splicing"))
  gene_info$group <- paste0(gene_info$context, "|", gene_info$type)

  region_data <- lapply(seq_len(n_regions), function(i) {
    # the first region does not have all the groups
    g <- if (i == 1) gene_info[1:2, ] else gene_info[rep(1:4, each = 3), ]
    z_gene <- data.frame(id = paste0("gene", i, "_", seq_len(nrow(g))),
                         z = rnorm(nrow(g), sd = 2),
                         type = g$type, context = g$context, group = g$group)
    z_snp <- data.frame(id = paste0("rs", i, "_", seq_len(n_snps)),
                        z = rnorm(n_snps, sd = 1.5),
                        type = "SNP", context = "SNP", group = "SNP")
    list(region_id = paste0("region", i), thin = 0.1,
         gid = z_gene$id, sid = z_snp$id,
         z_gene = z_gene, z_snp = z_snp,
         types = unique(c(z_gene$type, "SNP")),
         contexts = unique(c(z_gene$context, "SNP")),
         groups = unique(c(z_gene$group, "SNP")))
  })
  names(region_data) <- paste0("region", seq_len(n_regions))
  region_data
}

# direct (slow) implementation of the EM updates
run_direct_EM <- function(region_data, group_prior, group_prior_var, var_structure,
                          null_method, niter) {
  loglik_iters <- c()
  for (iter in seq_len(niter)) {
    loglik <- 0
    res <- NULL
    for (x in region_data) {
      df <- rbind(x$z_gene, x$z_snp)
      ser_res <- ctwas_ser_rss(df$z,
                               prior_variance = group_prior_var[df$group],
                               prior_weights = group_prior[df$group],
                               null_method = null_method)
      df$pip <- ser_res$alpha
      df$mu2 <- ser_res$mu2
      loglik <- loglik + ser_res$loglik
      res <- rbind(res, df)
    }
    loglik_iters <- c(loglik_iters, loglik)

    for (group in names(group_prior)) {
      group_prior[group] <- mean(res$pip[res$group == group])

      # variables sharing the prior variance with this group
      first <- res[match(group, res$group), ]
      shared <- switch(var_structure,
                       "independent" = res$group == group,
                       "shared_all" = rep(TRUE, nrow(res)),
                       "shared_nonSNP" = (res$group == "SNP") == (group == "SNP"),
                       "shared_type" = res$type == first$type,
                       "shared_context" = res$context == first$context,
                       "fixed" = NULL)
      if (!is.null(shared)) {
        group_prior_var[group] <-
          sum(res$pip[shared] * res$mu2[shared]) / sum(res$pip[shared])
      }
    }
  }
  list(group_prior = group_prior, group_prior_var = group_prior_var,
       loglik_iters = loglik_iters, group_size = table(res$group))
}

test_that("fit_EM matches direct EM updates for all prior variance structures", {
  set.seed(1)
  region_data <- simulate_EM_region_data()
  init_group_prior <- c("liver|expression" = 0.02, "liver|splicing" = 0.03,
                        "adipose|expression" = 0.01, "adipose|splicing" = 0.05,
                        "SNP" = 0.001)
  init_group_prior_var <- c("liver|expression" = 20, "liver|splicing" = 30,
                            "adipose|expression" = 25, "adipose|splicing" = 15,
                            "SNP" = 10)

  settings <- expand.grid(
    var_structure = c("shared_all", "shared_type", "shared_context",
                      "shared_nonSNP", "independent", "fixed"),
    null_method = c("ctwas", "susie", "none"),
    stringsAsFactors = FALSE)

  for (i in seq_len(nrow(settings))) {
    var_structure <- settings$var_structure[i]
    null_method <- settings$null_method[i]
    label <- paste(var_structure, null_method)

    res <- fit_EM(region_data,
                  niter = 3,
                  init_group_prior = init_group_prior,
                  init_group_prior_var = init_group_prior_var,
                  group_prior_var_structure = var_structure,
                  null_method = null_method,
                  force_run_niter = TRUE,
                  warn_converge_fail = FALSE)
    expected <- run_direct_EM(region_data, init_group_prior, init_group_prior_var,
                              var_structure, null_method, niter = 3)
    groups <- names(res$group_prior)

    expect_setequal(groups, names(init_group_prior))
    expect_equal(res$group_prior, expected$group_prior[groups], label = label)
    expect_equal(res$group_prior_var, expected$group_prior_var[groups], label = label)
    expect_equal(unname(res$loglik_iters), expected$loglik_iters, label = label)
    expect_equal(res$group_size,
                 setNames(as.numeric(expected$group_size[groups]), groups), label = label)
    expect_equal(res$group_prior_iters[, "iter3"], res$group_prior, label = label)
    expect_equal(res$group_prior_var_iters[, "iter3"], res$group_prior_var, label = label)
  }
})

test_that("fit_EM uses default priors when initial values are not provided", {
  set.seed(1)
  region_data <- simulate_EM_region_data()

  res <- fit_EM(region_data, niter = 1, null_method = "ctwas",
                group_prior_var_structure = "independent",
                warn_converge_fail = FALSE)

  # default priors: 1/p and 50
  loglik <- sum(sapply(region_data, function(x) {
    z <- c(x$z_gene$z, x$z_snp$z)
    p <- length(z)
    ctwas_ser_rss(z, prior_variance = rep(50, p), prior_weights = rep(1/p, p),
                  null_method = "ctwas")$loglik
  }))
  expect_equal(unname(res$loglik_iters), loglik)

  # results of a single iteration are kept as matrices
  expect_equal(dim(res$group_prior_iters), c(5L, 1L))
  expect_equal(dim(res$group_prior_var_iters), c(5L, 1L))

  expect_error(fit_EM(region_data, niter = 1, group_prior_var_structure = "fixed"),
               "init_group_prior_var is needed")
})

test_that("est_param works with one iteration and thin < 1", {
  set.seed(1)
  region_data <- simulate_EM_region_data()

  capture.output({
    param <- suppressWarnings(est_param(region_data,
                                        niter_prefit = 1,
                                        niter = 1,
                                        min_group_size = 1,
                                        min_p_single_effect = 0,
                                        null_method = "ctwas"))
  })

  expect_equal(param$group_prior_iters[, "iter1"], param$group_prior)
})
