#' @title Runs EM to estimate parameters using cTWAS SER model
#'
#' @param region_data a list object with the susie input data for each region
#'
#' @param groups a vector of the groups to estimate parameters
#'
#' @param niter the maximum number of iterations of the EM algorithm to perform
#'
#' @param init_group_prior a vector of initial prior inclusion probabilities for SNPs and genes.
#'
#' @param init_group_prior_var a vector of initial prior variances for SNPs and gene effects.
#'
#' @param group_prior_var_structure a string indicating the structure to put on the prior variance parameters.
#' "shared_all" allows all groups to share the same variance parameter.
#' "shared_type" allows all groups in one molecular QTL type to share the same variance parameter.
#' "shared_context" allows all groups in one context (tissue, cell type, condition) to share the same variance parameter.
#' "shared_nonSNP" allows all non-SNP groups to share the same variance parameter.
#' "independent" allows all groups to have their own separate variance parameters.
#'
#' @param null_method Method to compute null weight, options: "ctwas", "susie" or "none".
#'
#' @param EM_tol A small, non-negative number specifying the convergence
#'   tolerance of log-likelihood for the EM iterations.
#'
#' @param force_run_niter If TRUE, run all the \code{niter} iterations.
#'
#' @param warn_converge_fail If \code{warn_converge_fail = TRUE},
#'   prints a warning message when EM algorithm does not converge.
#'
#' @param ncore The number of cores used to parallelize over regions
#'
#' @param verbose If TRUE, print detail messages
#'
#' @return a list of estimated parameters
#'
#' @importFrom logging loginfo
#' @importFrom parallel mclapply
#'
#'
#' @keywords internal
#'
fit_EM <- function(
    region_data,
    groups,
    niter = 30,
    init_group_prior = NULL,
    init_group_prior_var = NULL,
    group_prior_var_structure = c("shared_all", "shared_type", "shared_context",
                                  "shared_nonSNP", "independent", "fixed"),
    null_method = c("ctwas", "susie", "none"),
    EM_tol = 1e-4,
    force_run_niter = FALSE,
    warn_converge_fail = TRUE,
    ncore = 1,
    verbose = FALSE) {

  group_prior_var_structure <- match.arg(group_prior_var_structure)
  null_method <- match.arg(null_method)

  # get groups from region_data
  if (missing(groups)) {
    groups <- unique(unlist(lapply(region_data, "[[", "groups")))
    groups <- c(setdiff(groups, "SNP"), "SNP")
  }

  if (group_prior_var_structure == "fixed" && is.null(init_group_prior_var)) {
    stop("init_group_prior_var is needed when using fixed group_prior_var_structure")
  }

  # set pi_prior and V_prior based on init_group_prior and init_group_prior_var
  res <- initialize_group_priors(init_group_prior[groups],
                                 init_group_prior_var[groups],
                                 groups)
  pi_prior <- res$pi_prior
  V_prior <- res$V_prior
  rm(res)

  # prepare the data that stay the same across EM iterations
  EM_data <- prepare_EM_data(region_data, groups, group_prior_var_structure)
  region_cache <- EM_data$region_cache
  group_idx <- EM_data$group_idx
  group_size <- EM_data$group_size
  var_idx <- EM_data$var_idx
  rm(EM_data)

  # store estimated group priors from all iterations
  group_prior_iters <- matrix(NA_real_, nrow = length(groups), ncol = niter)
  rownames(group_prior_iters) <- groups
  colnames(group_prior_iters) <- paste0("iter", seq_len(niter))

  group_prior_var_iters <- matrix(NA_real_, nrow = length(groups), ncol = niter)
  rownames(group_prior_var_iters) <- groups
  colnames(group_prior_var_iters) <- paste0("iter", seq_len(niter))

  # initialize loglik to NA
  loglik_iters <- rep(NA_real_, niter + 1)
  loglik_iters[1] <- -Inf
  converged <- FALSE

  # run EM iterations
  for (iter in seq_len(niter)) {
    if (verbose) {
      loginfo("Start EM iteration %d.", iter)
    }

    # E-step: fit SER model for each region
    all_ser_res_list <- mclapply_check(region_cache, function(region) {
      compute_region_EM_stats(region$z, region$group_idx,
                              pi_prior, V_prior,
                              null_method = null_method)
    }, mc.cores = ncore, stop_if_missing = TRUE)

    # M-step: aggregate posterior statistics by group
    # column 1: sum(pip)
    # column 2: sum(pip * mu2)
    ser_stats <- do.call(rbind, lapply(all_ser_res_list, "[[", "stats"))
    group_stats <- rowsum(ser_stats, group_idx, reorder = TRUE)

    # update estimated group_prior
    pi_prior[] <- group_stats[, 1] / group_size
    group_prior_iters[, iter] <- pi_prior

    if (verbose) {
      loginfo("Iteration %d, group_prior {%s}: {%s}",
              iter, names(pi_prior), format(pi_prior, digits = 4))
    }

    # update estimated group_prior_var
    # aggregate posterior statistics across groups sharing prior variances
    if (group_prior_var_structure != "fixed") {
      var_stats <- rowsum(group_stats, var_idx, reorder = TRUE)
      V_prior[] <- var_stats[var_idx, 2] / var_stats[var_idx, 1]
    }

    group_prior_var_iters[, iter] <- V_prior

    if (verbose) {
      loginfo("Iteration %d, group_prior_var {%s}: {%s}",
              iter, names(V_prior), format(V_prior, digits = 4))
    }

    # compute log-likelihood across all regions
    loglik_iters[iter + 1] <- sum(vapply(all_ser_res_list, "[[",
                                        numeric(1), "loglik"))

    # release intermediate results before the next iteration
    rm(all_ser_res_list, ser_stats, group_stats)

    # check EM convergence
    if (abs(loglik_iters[iter + 1] - loglik_iters[iter]) < EM_tol) {
      converged <- TRUE

      # stop EM if converged
      if (!force_run_niter) {
        loginfo("EM converged after %d iterations.", iter)
        break
      }
    }

    if (iter %% 10 == 0) {
      loginfo("%d iterations done.", iter)
    }
  }

  niter <- iter

  # remove first (-Inf) entry and trailing NAs
  loglik_iters <- loglik_iters[2:(niter + 1)]
  names(loglik_iters) <- paste0("iter", seq_along(loglik_iters))

  # remove trailing NAs
  group_prior_iters <- group_prior_iters[, seq_len(niter), drop = FALSE]
  group_prior_var_iters <- group_prior_var_iters[, seq_len(niter), drop = FALSE]

  if (!converged) {
    if (warn_converge_fail) {
      warning(paste("EM did not converge in", niter,
                    "iterations! Please increase niter."))
    }
  }

  return(list("group_prior" = pi_prior,
              "group_prior_var" = V_prior,
              "group_prior_iters" = group_prior_iters,
              "group_prior_var_iters" = group_prior_var_iters,
              "group_prior_var_structure" = group_prior_var_structure,
              "group_size" = group_size,
              "loglik_iters" = loglik_iters,
              "converged" = converged,
              "niter" = niter))
}

# Prepares the data that stay the same across EM iterations
#
# Returns a list of:
#   region_cache: z-scores and group indices of the variables in each region
#   group_idx: group indices of the variables across all regions
#   group_size: number of variables in each group
#   var_idx: index of the prior variance parameter used by each group,
#            groups with the same index share the same prior variance
prepare_EM_data <- function(region_data, groups, group_prior_var_structure) {

  # cache z-scores and group indices for each region
  region_ids <- names(region_data)

  region_cache <- lapply(region_ids, function(region_id) {
    regiondata <- region_data[[region_id]]

    if (is.null(regiondata$z) || is.null(regiondata$gs_group)) {
      regiondata <- extract_region_data(region_data, region_id)
    }

    z <- regiondata[["z"]]
    group_idx <- match(regiondata[["gs_group"]], groups)

    if (length(z) < 2) {
      stop(paste(length(z), "variables in the region", region_id, "\n",
                 "At least two variables in a region are needed to run SER model"))
    }

    if (anyNA(group_idx)) {
      stop(paste("Unmatched groups in region", region_id))
    }

    list(z = z,
         group_idx = group_idx)
  })
  names(region_cache) <- region_ids

  # group indices and group sizes across all regions
  group_idx <- unlist(lapply(region_cache, "[[", "group_idx"),
                      use.names = FALSE)

  group_size <- as.numeric(tabulate(group_idx, nbins = length(groups)))
  names(group_size) <- groups

  if (any(group_size == 0)) {
    stop("No variables found for groups: ",
         paste(groups[group_size == 0], collapse = ", "))
  }

  # determine which groups share the same prior variance
  # group names are "context|type" or "SNP"
  var_group <- switch(
    group_prior_var_structure,
    "shared_all" = rep("all", length(groups)),
    "shared_nonSNP" = ifelse(groups == "SNP", "SNP", "nonSNP"),
    "shared_type" = sub("^.*\\|", "", groups),     # "context|type" -> "type"
    "shared_context" = sub("\\|.*$", "", groups),  # "context|type" -> "context"
    "independent" = groups,
    "fixed" = groups
  )
  var_idx <- match(var_group, unique(var_group))

  return(list("region_cache" = region_cache,
              "group_idx" = group_idx,
              "group_size" = group_size,
              "var_idx" = var_idx))
}

# Fits SER model for a single region, and
# returns only the statistics needed to update the parameters in EM
#
# Returns a list of:
#   stats: a matrix with one row per variable, and two columns: pip, pip * mu2
#   loglik: log-likelihood of the region
compute_region_EM_stats <- function(z, group_idx, pi_prior, V_prior,
                                    null_method = c("ctwas", "susie", "none")) {

  null_method <- match.arg(null_method)

  # set priors and prior variances, using defaults if they contain NAs
  priors <- set_region_susie_priors(pi_prior, V_prior, group_idx, L = 1,
                                    null_method = "none")

  # fit SER model
  ser_res <- ctwas_ser_rss(z = z,
                           prior_weights = priors$prior,
                           prior_variance = priors$V,
                           null_method = null_method)
  pip <- drop(ser_res$alpha)
  mu2 <- drop(ser_res$mu2)

  return(list("stats" = cbind(pip, pip * mu2),
              "loglik" = ser_res$loglik))
}
