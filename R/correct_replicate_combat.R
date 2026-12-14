# Replicate ComBat: location (optional scale) from cross-batch replicates,
# with gene-wise empirical Bayes. Default mean_only = TRUE.

#' Replicate ComBat batch correction
#'
#' Estimates batch location (and optionally scale) from replicate anchors:
#' samples whose \code{sample_id} appears in at least two batches. For each
#' gene and batch, the location effect is the average (or median) difference
#' between the sample's value in that batch and its cross-batch mean on the
#' standardized scale. Empirical Bayes shrinks gene-wise estimates using
#' sampling variances from the per-anchor residuals.
#'
#' By default only location is corrected (\code{mean_only = TRUE}). Set
#' \code{mean_only = FALSE} to also adjust scale when enough anchors are
#' available (\code{min_anchors_for_scale}).
#'
#' @param x matrix genes x samples (counts or log)
#' @param batch factor, length ncol(x)
#' @param sample_id factor of replicate IDs (IDs in >=2 batches act as anchors)
#' @param input_type "auto","counts","log"
#' @param ref_batch optional reference batch left uncorrected
#' @param mean_only logical; if TRUE (default), only location correction
#'   (scale parameters fixed at 1)
#' @param center "mean" or "median" aggregation of per-anchor differences
#' @param min_anchors_for_scale integer; when \code{mean_only = FALSE}, batches
#'   with fewer than this many anchors keep scale uncorrected
#' @param clip_counts logical; clip negatives when returning counts
#' @param round_counts logical; round counts on return
#' @param verbose logical
#' @return corrected matrix in the same format as the input
#' @export
#' @examples
#' set.seed(42)
#' counts <- matrix(rpois(80 * 16, 100), nrow = 80)
#' colnames(counts) <- paste0("S", seq_len(16))
#' batch <- factor(rep(c("A", "B"), each = 8))
#' counts[, batch == "B"] <- as.integer(counts[, batch == "B"] * 1.5)
#' sample_id <- factor(rep(seq_len(8), 2))
#' out <- correct_replicate_combat(
#'   counts, batch, sample_id, input_type = "counts", verbose = FALSE
#' )
#' dim(out)
correct_replicate_combat <- function(
  x, batch, sample_id,
  input_type = c("auto", "counts", "log"),
  ref_batch = NULL,
  mean_only = TRUE,
  center = c("mean", "median"),
  min_anchors_for_scale = 5L,
  clip_counts = TRUE,
  round_counts = FALSE,
  verbose = TRUE
) {
  input_type <- match.arg(input_type)
  center <- match.arg(center)
  mean_only <- isTRUE(mean_only)
  min_anchors_for_scale <- as.integer(min_anchors_for_scale)[1L]
  if (!is.finite(min_anchors_for_scale) || min_anchors_for_scale < 2L) {
    min_anchors_for_scale <- 2L
  }

  x <- as.matrix(x)
  storage.mode(x) <- "double"
  labs <- .normalize_labels(batch, sample_id)
  batch <- labs$batch
  sample_id <- labs$sample_id
  B <- levels(batch)
  G <- nrow(x)
  N <- ncol(x)
  n_batches <- length(B)

  if (input_type == "auto") {
    input_type <- detect_input_type(x)
    if (verbose) {
      message(sprintf("replicate_combat: auto-detected input type: %s", input_type))
    }
  }

  tf <- make_transform_cpm_log1p(x, input_type = input_type)
  X <- tf$forward(x)

  ref_batch <- validate_ref_batch(ref_batch, batch, sample_id)
  anchor_info <- identify_anchors(batch, sample_id, min_batches = 2)
  anchor_ids <- anchor_info$anchor_ids
  batches_without_anchors <- anchor_info$coverage$batches_without_anchors
  anchored_batches <- setdiff(B, batches_without_anchors)

  if (verbose) {
    message(sprintf(
      "replicate_combat: %d anchor IDs, mean_only=%s, center=%s",
      length(anchor_ids), mean_only, center
    ))
  }

  # Standardize genes (mean 0, pooled variance 1)
  grand_mean <- rowMeans(X, na.rm = TRUE)
  X_centered <- X - grand_mean
  var_pooled <- apply(X_centered, 1L, function(r) {
    r_finite <- r[is.finite(r)]
    if (length(r_finite) < 2L) return(1)
    var_r <- stats::var(r_finite, na.rm = TRUE)
    if (!is.finite(var_r) || var_r <= 0) return(1)
    var_r
  })
  sqrt_var_pooled <- sqrt(pmax(var_pooled, 1e-8))
  stand_mean <- matrix(grand_mean, nrow = G, ncol = N)
  s_data <- (X - stand_mean) / sqrt_var_pooled
  s_data[!is.finite(s_data)] <- 0

  # Location (and optional scale) from replicate anchors
  gamma_gb <- matrix(0, nrow = G, ncol = n_batches, dimnames = list(rownames(X), B))
  gamma_ss_gb <- matrix(NA_real_, nrow = G, ncol = n_batches, dimnames = list(rownames(X), B))
  n_anchors_gb <- matrix(0, nrow = G, ncol = n_batches, dimnames = list(rownames(X), B))
  delta_gb <- matrix(1, nrow = G, ncol = n_batches, dimnames = list(rownames(X), B))

  for (b in B) {
    cols_b <- which(batch == b)
    if (!length(cols_b)) next
    s_in_b <- intersect(anchor_ids, as.character(sample_id[cols_b]))
    if (!length(s_in_b)) next

    contrib_mat <- matrix(NA_real_, nrow = G, ncol = length(s_in_b))
    residual_list <- list()

    for (k in seq_along(s_in_b)) {
      sid <- s_in_b[k]
      idxs_all <- which(sample_id == sid)
      idxs_b <- idxs_all[batch[idxs_all] == b]
      if (!length(idxs_b)) next

      if (length(idxs_all) > 1L) {
        mu_sid_std <- rowMeans(s_data[, idxs_all, drop = FALSE], na.rm = TRUE)
      } else {
        mu_sid_std <- as.numeric(s_data[, idxs_all, drop = TRUE])
      }

      if (length(idxs_b) == 1L) {
        contrib <- as.numeric(s_data[, idxs_b]) - mu_sid_std
      } else {
        contrib <- rowMeans(s_data[, idxs_b, drop = FALSE], na.rm = TRUE) - mu_sid_std
      }
      contrib_mat[, k] <- contrib

      if (!mean_only) {
        residual_list[[length(residual_list) + 1L]] <-
          s_data[, idxs_b, drop = FALSE] - mu_sid_std
      }
    }

    n_v <- rowSums(is.finite(contrib_mat))
    n_anchors_gb[, b] <- n_v
    if (center == "median") {
      gamma_gb[, b] <- apply(contrib_mat, 1L, function(v) {
        v <- v[is.finite(v)]
        if (!length(v)) return(0)
        stats::median(v)
      })
    } else {
      gamma_gb[, b] <- rowMeans(contrib_mat, na.rm = TRUE)
      gamma_gb[!is.finite(gamma_gb[, b]), b] <- 0
    }
    # Sample variance of per-anchor contributions (for SE of the mean)
    gamma_ss_gb[, b] <- apply(contrib_mat, 1L, function(v) {
      v <- v[is.finite(v)]
      if (length(v) < 2L) return(NA_real_)
      stats::var(v)
    })

    if (!mean_only && length(s_in_b) >= min_anchors_for_scale &&
        length(residual_list) > 0L) {
      all_res <- do.call(cbind, residual_list)
      delta_gb[, b] <- apply(all_res, 1L, function(r) {
        r_finite <- r[is.finite(r)]
        if (length(r_finite) < 2L) return(1)
        var_r <- stats::var(r_finite, na.rm = TRUE)
        if (!is.finite(var_r) || var_r <= 0) return(1)
        var_r
      })
    }
  }

  if (verbose) message("replicate_combat: EB shrinkage (location)")
  gamma_star <- .ebayes_shrink_location_se(
    gamma_gb, gamma_ss_gb, n_anchors_gb, verbose = verbose
  )

  if (mean_only) {
    delta_star <- matrix(1, nrow = G, ncol = n_batches, dimnames = dimnames(delta_gb))
  } else {
    if (verbose) message("replicate_combat: EB shrinkage (scale)")
    delta_star <- .ebayes_shrink_scale_se(
      delta_gb, n_anchors_gb, verbose = verbose
    )
  }

  # Recenter relative to ref_batch or across anchored batches; freeze no-anchor batches
  if (!is.null(ref_batch)) {
    jref <- match(ref_batch, B)
    if (length(anchored_batches)) {
      gamma_star[, anchored_batches] <- sweep(
        gamma_star[, anchored_batches, drop = FALSE], 1L, gamma_star[, jref], "-"
      )
      if (!mean_only) {
        delta_star[, anchored_batches] <- sweep(
          delta_star[, anchored_batches, drop = FALSE],
          1L, pmax(delta_star[, jref], 1e-6), "/"
        )
      }
    }
    gamma_star[, jref] <- 0
    delta_star[, jref] <- 1
    if (verbose) {
      message(sprintf("replicate_combat: reference batch '%s' uncorrected", ref_batch))
    }
  } else if (length(anchored_batches)) {
    gamma_mean <- rowMeans(gamma_star[, anchored_batches, drop = FALSE], na.rm = TRUE)
    gamma_star[, anchored_batches] <- sweep(
      gamma_star[, anchored_batches, drop = FALSE], 1L, gamma_mean, "-"
    )
    if (!mean_only) {
      delta_geom_mean <- exp(rowMeans(
        log(pmax(delta_star[, anchored_batches, drop = FALSE], 1e-6)),
        na.rm = TRUE
      ))
      delta_star[, anchored_batches] <- sweep(
        delta_star[, anchored_batches, drop = FALSE],
        1L, pmax(delta_geom_mean, 1e-6), "/"
      )
    }
  }

  if (length(batches_without_anchors)) {
    gamma_star[, batches_without_anchors] <- 0
    delta_star[, batches_without_anchors] <- 1
  }

  bayesdata <- s_data
  for (j in seq_along(B)) {
    cols <- which(batch == B[j])
    if (!length(cols)) next
    g <- gamma_star[, j]
    d <- pmax(delta_star[, j], 1e-8)
    g[!is.finite(g)] <- 0
    d[!is.finite(d) | d <= 0] <- 1
    bayesdata[, cols] <- (bayesdata[, cols] - g) / sqrt(d)
  }

  Xc <- sweep(bayesdata, 1L, sqrt_var_pooled, "*")
  Xc <- sweep(Xc, 1L, grand_mean, "+")

  if (!is.null(ref_batch)) {
    cols_ref <- which(batch == ref_batch)
    if (length(cols_ref)) Xc[, cols_ref] <- X[, cols_ref]
  }

  if (tf$input_type == "counts") {
    out <- tf$inverse_counts_from_log(Xc)
    out <- .post_counts_guard(out, clip_counts, round_counts)
    return(out)
  }
  Xc
}

#' @noRd
.ebayes_shrink_location_se <- function(
  gamma_gb, gamma_ss_gb, n_anchors_gb, verbose = TRUE
) {
  gamma_star <- gamma_gb
  n_batches <- ncol(gamma_gb)

  for (j in seq_len(n_batches)) {
    gamma_j <- gamma_gb[, j]
    n_j <- n_anchors_gb[, j]
    ss_j <- gamma_ss_gb[, j]

    has_any <- n_j >= 1L
    if (sum(has_any) < 10L) {
      if (verbose && j == 1L) {
        message("  Insufficient anchor support for EB; using raw location estimates")
      }
      next
    }

    prior_mean <- mean(gamma_j[has_any], na.rm = TRUE)
    prior_var <- stats::var(gamma_j[has_any], na.rm = TRUE)
    if (!is.finite(prior_mean)) prior_mean <- 0
    if (!is.finite(prior_var) || prior_var <= 0) prior_var <- 1

    ok_ss <- is.finite(ss_j) & n_j >= 2L
    pooled_ss <- if (any(ok_ss)) {
      stats::median(ss_j[ok_ss], na.rm = TRUE)
    } else {
      prior_var
    }
    if (!is.finite(pooled_ss) || pooled_ss <= 0) pooled_ss <- prior_var

    samp_var <- rep(Inf, length(gamma_j))
    idx2 <- which(n_j >= 2L & is.finite(ss_j))
    if (length(idx2)) {
      samp_var[idx2] <- pmax(ss_j[idx2], 1e-12) / n_j[idx2]
    }
    idx1 <- which(n_j == 1L)
    if (length(idx1)) {
      samp_var[idx1] <- pooled_ss
    }

    weight <- prior_var / (prior_var + samp_var)
    weight[!is.finite(weight)] <- 0
    weight[!has_any] <- 0

    gamma_star[, j] <- weight * gamma_j + (1 - weight) * prior_mean
    gamma_star[!has_any, j] <- 0
  }

  gamma_star
}

#' @noRd
.ebayes_shrink_scale_se <- function(delta_gb, n_anchors_gb, verbose = TRUE) {
  log_delta_gb <- log(pmax(delta_gb, 1e-6))
  delta_star <- delta_gb
  n_batches <- ncol(delta_gb)

  for (j in seq_len(n_batches)) {
    log_delta_j <- log_delta_gb[, j]
    n_j <- n_anchors_gb[, j]
    has_support <- n_j >= 3L
    if (sum(has_support) < 10L) {
      if (verbose && j == 1L) {
        message("  Insufficient anchor support for scale EB; leaving scale uncorrected where unsupported")
      }
      next
    }

    log_supported <- log_delta_j[has_support]
    prior_mean <- mean(log_supported, na.rm = TRUE)
    prior_var <- stats::var(log_supported, na.rm = TRUE)
    if (!is.finite(prior_mean)) prior_mean <- 0
    if (!is.finite(prior_var) || prior_var <= 0) prior_var <- 1

    samp_var <- prior_var / pmax(n_j - 1, 1)
    samp_var[!has_support] <- Inf
    weight <- prior_var / (prior_var + samp_var)
    weight[!is.finite(weight)] <- 0

    log_star <- weight * log_delta_j + (1 - weight) * prior_mean
    delta_star[, j] <- exp(log_star)
    delta_star[!has_support, j] <- 1
  }

  delta_star
}
