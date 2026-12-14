#!/usr/bin/env Rscript
# Full SEQC grid with Monte Carlo design replicates:
#   imbalance scenarios x anchors n=2..10 x methods x n_mc draws
#
# Each MC draw re-samples C/D anchor pools and A/B libraries.
# Metrics are stored per draw; mean and SD are aggregated per configuration.
#
# MDS / DE scatter figures are written only for mc_rep == 1 (exemplar).
# Trend plots with mean +/- SD are written for key metrics.
#
# Usage:
#   Rscript inst/scripts/experiment_imbalance_mds_de_grid.R
#   Rscript inst/scripts/experiment_imbalance_mds_de_grid.R --n-mc=10
#   N_MC=5 Rscript inst/scripts/experiment_imbalance_mds_de_grid.R
#
# Outputs under man/figures/readme/imbalance_grid/

suppressPackageStartupMessages({
  library(anchorCorrectR)
  library(sva)
  library(ggplot2)
})

out_dir <- file.path("man", "figures", "readme", "imbalance_grid")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- CLI / env: number of MC replicates per configuration ----
parse_n_mc <- function() {
  n <- Sys.getenv("N_MC", unset = "")
  if (nzchar(n)) return(as.integer(n))
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 0L) return(10L)
  for (a in args) {
    if (grepl("^--n-mc=", a)) return(as.integer(sub("^--n-mc=", "", a)))
    if (grepl("^[0-9]+$", a)) return(as.integer(a))
  }
  10L
}
n_mc <- parse_n_mc()
stopifnot(is.finite(n_mc), n_mc >= 1L)
message("Monte Carlo replicates per configuration: ", n_mc)

counts <- as.matrix(read.delim(
  system.file("extdata", "counts.tsv.gz", package = "anchorCorrectR"),
  row.names = 1, check.names = FALSE
))
meta <- read.delim(
  system.file("extdata", "metadata.tsv.gz", package = "anchorCorrectR"),
  check.names = FALSE
)
stopifnot(identical(colnames(counts), meta$ID))

cd <- meta[meta$Sample %in% c("C", "D"), ]
cd_anchor_ids <- names(which(tapply(cd$Platform, cd$IDR, function(z) {
  all(c("ILLUMINA", "ABI_SOLID") %in% z)
})))
c_all <- cd_anchor_ids[grepl("^C", cd_anchor_ids)]
d_all <- cd_anchor_ids[grepl("^D", cd_anchor_ids)]
stopifnot(length(c_all) >= 5L, length(d_all) >= 5L)

pick_ab <- function(meta_ab, sample_label, n_ilm, n_solid) {
  ilm <- meta_ab$ID[meta_ab$Sample == sample_label & meta_ab$Platform == "ILLUMINA"]
  sol <- meta_ab$ID[meta_ab$Sample == sample_label & meta_ab$Platform == "ABI_SOLID"]
  out <- character(0)
  if (n_ilm > 0L) out <- c(out, sample(ilm, n_ilm))
  if (n_solid > 0L) out <- c(out, sample(sol, n_solid))
  out
}

comp <- list(
  `2`  = list(c = 1L, d = 1L),
  `3`  = list(c = 2L, d = 1L),
  `4`  = list(c = 2L, d = 2L),
  `5`  = list(c = 3L, d = 2L),
  `6`  = list(c = 3L, d = 3L),
  `7`  = list(c = 4L, d = 3L),
  `8`  = list(c = 4L, d = 4L),
  `9`  = list(c = 5L, d = 4L),
  `10` = list(c = 5L, d = 5L)
)

scenarios <- c("balanced", "mild", "strong", "confounded")
n_vec <- 2:10
methods <- c("shift", "replicate_combat", "combatseq")
method_labels <- c(
  before = "Before",
  shift = "shift",
  combat = "anchor-aware ComBat",
  combatseq = "ComBat_seq"
)

# Draw one full design (C/D pools + A/B) under a given seed
draw_design <- function(scenario, seed) {
  set.seed(seed)
  c_ids <- sample(c_all, 5)
  d_ids <- sample(d_all, 5)
  anchor_sets <- lapply(comp, function(cd_n) {
    c(c_ids[seq_len(cd_n$c)], d_ids[seq_len(cd_n$d)])
  })

  ab <- meta[meta$Sample %in% c("A", "B"), ]
  ids_ab <- switch(
    scenario,
    balanced   = c(pick_ab(ab, "A", 8, 7),  pick_ab(ab, "B", 8, 7)),
    mild       = c(pick_ab(ab, "A", 11, 4), pick_ab(ab, "B", 11, 4)),
    strong     = c(pick_ab(ab, "A", 14, 1), pick_ab(ab, "B", 14, 1)),
    confounded = c(pick_ab(ab, "A", 15, 0), pick_ab(ab, "B", 0, 15)),
    stop("Unknown scenario: ", scenario)
  )
  meta_ab <- ab[ab$ID %in% ids_ab, ]
  stopifnot(nrow(meta_ab) == 30)
  list(
    seed = seed,
    c_ids = c_ids,
    d_ids = d_ids,
    anchor_sets = anchor_sets,
    meta_ab = meta_ab
  )
}

to_log <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  lib <- colSums(x, na.rm = TRUE)
  lib[lib <= 0 | !is.finite(lib)] <- 1
  cpm <- t(t(x) / lib) * 1e6
  X <- log1p(pmax(cpm, 0))
  X[!is.finite(X)] <- 0
  X
}

logfc_ab <- function(x, biology, sample_ids = colnames(x)) {
  biology <- as.character(biology)
  names(biology) <- sample_ids
  keep <- biology %in% c("A", "B")
  x <- x[, keep, drop = FALSE]
  biology <- biology[keep]
  if (sum(biology == "A") < 1L || sum(biology == "B") < 1L) {
    stop("Need at least one A and one B sample for logFC")
  }
  mu_a <- rowMeans(x[, biology == "A", drop = FALSE])
  mu_b <- rowMeans(x[, biology == "B", drop = FALSE])
  mu_a - mu_b
}

illumina_truth_logfc <- function(meta_ab_used) {
  used_ids <- meta_ab_used$ID
  ab_all <- meta[meta$Sample %in% c("A", "B") & meta$Platform == "ILLUMINA", ]
  holdout <- ab_all[!ab_all$ID %in% used_ids, , drop = FALSE]
  if (sum(holdout$Sample == "A") < 1L || sum(holdout$Sample == "B") < 1L) {
    stop("Held-out Illumina A/B truth set is empty for A or B")
  }
  x_truth <- counts[, holdout$ID, drop = FALSE]
  list(
    logfc = logfc_ab(to_log(x_truth), holdout$Sample, holdout$ID),
    n_A = sum(holdout$Sample == "A"),
    n_B = sum(holdout$Sample == "B"),
    ids = holdout$ID
  )
}

mds_one <- function(x, batch, biology, panel_label) {
  m <- mds_samples(x, input_type = "counts")
  m$batch <- batch[match(m$sample, colnames(x))]
  m$biology <- biology[match(m$sample, colnames(x))]
  m$panel <- panel_label
  m
}

plot_mds_grid <- function(counts_use, outs, batch, biology, scenario, n_rep, n_c, n_d) {
  panels <- list(mds_one(counts_use, batch, biology, method_labels[["before"]]))
  for (m in methods) {
    panels[[length(panels) + 1L]] <- mds_one(
      outs[[m]], batch, biology, method_labels[[m]]
    )
  }
  df <- do.call(rbind, panels)
  df$panel <- factor(df$panel, levels = unname(method_labels[c("before", methods)]))

  ggplot(df, aes(x = Dim1, y = Dim2, color = batch, shape = biology)) +
    geom_point(size = 2.0, alpha = 0.9) +
    facet_wrap(~ panel, nrow = 1) +
    labs(
      title = sprintf(
        "MDS · %s · n=%d anchors (%dC+%dD) · MC#1",
        scenario, n_rep, n_c, n_d
      ),
      x = "MDS 1", y = "MDS 2", color = "Batch", shape = "Biology"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "bottom"
    )
}

plot_de_scatters <- function(truth_fc, corrected_fcs, scenario, n_rep, n_c, n_d) {
  rows <- lapply(names(corrected_fcs), function(m) {
    y <- corrected_fcs[[m]]
    common <- intersect(names(truth_fc), names(y))
    data.frame(
      truth = truth_fc[common],
      corrected = y[common],
      method = method_labels[[m]],
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, rows)
  df$method <- factor(df$method, levels = unname(method_labels[methods]))

  lab_df <- do.call(rbind, lapply(split(df, df$method), function(d) {
    data.frame(
      method = d$method[1],
      label = sprintf(
        "Pearson=%.3f\nSpearman=%.3f",
        cor(d$truth, d$corrected, use = "complete.obs", method = "pearson"),
        cor(d$truth, d$corrected, use = "complete.obs", method = "spearman")
      ),
      stringsAsFactors = FALSE
    )
  }))

  lim <- range(c(df$truth, df$corrected), finite = TRUE)
  ggplot(df, aes(x = truth, y = corrected)) +
    geom_point(alpha = 0.15, size = 0.4, color = "grey30") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "firebrick") +
    geom_text(
      data = lab_df,
      aes(x = -Inf, y = Inf, label = label),
      hjust = -0.05, vjust = 1.2, size = 3.2, inherit.aes = FALSE
    ) +
    facet_wrap(~ method, nrow = 1) +
    coord_equal(xlim = lim, ylim = lim) +
    labs(
      title = sprintf(
        "A vs B logFC vs Illumina gold standard · %s · n=%d (%dC+%dD) · MC#1",
        scenario, n_rep, n_c, n_d
      ),
      x = "Illumina-only gold-standard logFC (A - B)",
      y = "Corrected logFC (A - B)"
    ) +
    theme_bw(base_size = 11) +
    theme(
      strip.text = element_text(face = "bold", size = 9),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
}

de_metrics <- function(truth_fc, corrected_fc, top_n = 500L) {
  common <- intersect(names(truth_fc), names(corrected_fc))
  t <- truth_fc[common]
  y <- corrected_fc[common]
  pearson <- cor(t, y, use = "complete.obs", method = "pearson")
  spearman <- cor(t, y, use = "complete.obs", method = "spearman")
  ord <- order(abs(t), decreasing = TRUE)
  top <- ord[seq_len(min(top_n, length(ord)))]
  mae_top <- mean(abs(y[top] - t[top]), na.rm = TRUE)
  c(pearson = pearson, spearman = spearman, mae_top500 = mae_top)
}

metric_cols <- c(
  "pearson_vs_truth", "spearman_vs_truth", "mae_top500_vs_truth",
  "batch_var_before", "batch_var_after",
  "bio_var_before", "bio_var_after",
  "knn_jaccard", "hvg_overlap",
  "rmse_before", "rmse_after", "ari",
  "batch_delta", "bio_delta", "rmse_delta"
)

aggregate_mean_sd <- function(raw) {
  split_keys <- interaction(raw$scenario, raw$n_replicates, raw$method, drop = TRUE)
  parts <- split(raw, split_keys)
  do.call(rbind, lapply(parts, function(d) {
    out <- data.frame(
      scenario = as.character(d$scenario[1]),
      n_replicates = d$n_replicates[1],
      n_C = d$n_C[1],
      n_D = d$n_D[1],
      method = as.character(d$method[1]),
      n_mc = nrow(d),
      stringsAsFactors = FALSE
    )
    for (col in metric_cols) {
      if (!col %in% names(d)) next
      v <- d[[col]]
      out[[paste0(col, "_mean")]] <- mean(v, na.rm = TRUE)
      out[[paste0(col, "_sd")]] <- stats::sd(v, na.rm = TRUE)
    }
    out
  }))
}

rows <- list()
# Seeds: mc_rep=1 uses 123 to match README exemplar figures when possible
mc_seeds <- c(123L, 1000L + seq_len(max(0L, n_mc - 1L)))
mc_seeds <- mc_seeds[seq_len(n_mc)]

for (mc_i in seq_len(n_mc)) {
  seed <- mc_seeds[mc_i]
  message(sprintf("######## MC replicate %d / %d (seed=%d) ########", mc_i, n_mc, seed))

  for (scenario in scenarios) {
    des <- draw_design(scenario, seed)
    truth <- illumina_truth_logfc(des$meta_ab)
    message(sprintf(
      "=== MC%d scenario=%s | truth holdout A=%d B=%d | C pool=%s | D pool=%s ===",
      mc_i, scenario, truth$n_A, truth$n_B,
      paste(des$c_ids, collapse = ","), paste(des$d_ids, collapse = ",")
    ))

    for (n_rep in n_vec) {
      keep_idr <- des$anchor_sets[[as.character(n_rep)]]
      n_c <- sum(grepl("^C", keep_idr))
      n_d <- sum(grepl("^D", keep_idr))
      message(sprintf(
        "  -- n=%d (%dC+%dD): %s",
        n_rep, n_c, n_d, paste(keep_idr, collapse = ", ")
      ))

      meta_cd <- cd[cd$IDR %in% keep_idr, ]
      stopifnot(nrow(meta_cd) == 2L * n_rep)
      meta_use <- rbind(meta_cd, des$meta_ab)
      meta_use <- meta_use[match(intersect(meta_use$ID, colnames(counts)), meta_use$ID), ]
      counts_use <- counts[, meta_use$ID, drop = FALSE]
      batch     <- factor(meta_use$Platform)
      biology   <- factor(meta_use$Sample)
      sample_id <- factor(meta_use$IDR)

      outs <- list()
      outs$shift <- anchor_correct(
        counts_use, batch, sample_id, method = "shift", center = "mean",
        input_type = "counts", ref_batch = "ILLUMINA", verbose = FALSE
      )
      outs$replicate_combat <- anchor_correct(
        counts_use, batch, sample_id, method = "replicate_combat",
        input_type = "counts", ref_batch = "ILLUMINA", verbose = FALSE
      )
      message("     ComBat_seq ...")
      outs$combatseq <- sva::ComBat_seq(
        counts = counts_use,
        batch = as.character(batch),
        group = as.character(biology)
      )
      storage.mode(outs$combatseq) <- "double"
      dimnames(outs$combatseq) <- dimnames(counts_use)

      ab_idx <- meta_use$Sample %in% c("A", "B")
      bio_ab <- factor(meta_use$Sample[ab_idx])
      corrected_fcs <- lapply(outs, function(x) {
        logfc_ab(to_log(x[, ab_idx, drop = FALSE]), bio_ab, meta_use$ID[ab_idx])
      })
      before_fc <- logfc_ab(
        to_log(counts_use[, ab_idx, drop = FALSE]), bio_ab, meta_use$ID[ab_idx]
      )

      # Exemplar figures only for first MC draw
      if (mc_i == 1L) {
        p_mds <- plot_mds_grid(
          counts_use, outs, batch, biology, scenario, n_rep, n_c, n_d
        )
        ggsave(
          filename = file.path(out_dir, sprintf("mds_%s_n%d.png", scenario, n_rep)),
          plot = p_mds, width = 14, height = 3.8, dpi = 140
        )
        p_de <- plot_de_scatters(
          truth$logfc, corrected_fcs, scenario, n_rep, n_c, n_d
        )
        ggsave(
          filename = file.path(out_dir, sprintf("de_scatter_%s_n%d.png", scenario, n_rep)),
          plot = p_de, width = 12, height = 3.6, dpi = 140
        )
      }

      before_de <- de_metrics(truth$logfc, before_fc)
      rows[[length(rows) + 1L]] <- data.frame(
        mc_rep = mc_i,
        seed = seed,
        scenario = scenario,
        n_replicates = n_rep,
        n_C = n_c,
        n_D = n_d,
        method = "before",
        anchors = paste(keep_idr, collapse = ","),
        truth_n_A = truth$n_A,
        truth_n_B = truth$n_B,
        pearson_vs_truth = before_de[["pearson"]],
        spearman_vs_truth = before_de[["spearman"]],
        mae_top500_vs_truth = before_de[["mae_top500"]],
        batch_var_before = NA_real_,
        batch_var_after = NA_real_,
        bio_var_before = NA_real_,
        bio_var_after = NA_real_,
        knn_jaccard = NA_real_,
        hvg_overlap = NA_real_,
        rmse_before = NA_real_,
        rmse_after = NA_real_,
        ari = NA_real_,
        stringsAsFactors = FALSE
      )

      for (m in methods) {
        message("     assess: ", m)
        a <- assess_correction(
          counts_use, outs[[m]], batch, biology, sample_id,
          input_type = "counts", verbose = FALSE
        )
        dm <- de_metrics(truth$logfc, corrected_fcs[[m]])
        rows[[length(rows) + 1L]] <- data.frame(
          mc_rep = mc_i,
          seed = seed,
          scenario = scenario,
          n_replicates = n_rep,
          n_C = n_c,
          n_D = n_d,
          method = m,
          anchors = paste(keep_idr, collapse = ","),
          truth_n_A = truth$n_A,
          truth_n_B = truth$n_B,
          pearson_vs_truth = dm[["pearson"]],
          spearman_vs_truth = dm[["spearman"]],
          mae_top500_vs_truth = dm[["mae_top500"]],
          batch_var_before = a$pvca$before$batch_variance,
          batch_var_after  = a$pvca$after$batch_variance,
          bio_var_before   = a$pvca$before$biology_variance,
          bio_var_after    = a$pvca$after$biology_variance,
          knn_jaccard      = a$knn_jaccard,
          hvg_overlap      = a$hvg_overlap,
          rmse_before      = a$rmse_replicates$before,
          rmse_after       = a$rmse_replicates$after,
          ari              = a$adjusted_rand_index,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

raw_df <- do.call(rbind, rows)
raw_df$scenario <- factor(raw_df$scenario, levels = scenarios)
raw_df$method <- factor(raw_df$method, levels = c("before", methods))
raw_df$batch_delta <- raw_df$batch_var_after - raw_df$batch_var_before
raw_df$bio_delta   <- raw_df$bio_var_after - raw_df$bio_var_before
raw_df$rmse_delta  <- raw_df$rmse_after - raw_df$rmse_before

raw_path <- file.path(out_dir, "summary_metrics_raw.csv")
write.csv(raw_df, raw_path, row.names = FALSE)

agg_df <- aggregate_mean_sd(raw_df)
agg_df$scenario <- factor(agg_df$scenario, levels = scenarios)
agg_df$method <- factor(agg_df$method, levels = c("before", methods))
agg_df <- agg_df[order(agg_df$scenario, agg_df$n_replicates, agg_df$method), ]
rownames(agg_df) <- NULL

agg_path <- file.path(out_dir, "summary_metrics_mean_sd.csv")
write.csv(agg_df, agg_path, row.names = FALSE)

saveRDS(
  list(
    n_mc = n_mc,
    mc_seeds = mc_seeds,
    comp = comp,
    raw = raw_df,
    mean_sd = agg_df
  ),
  file.path(out_dir, "analysis_imbalance_grid.rds")
)

# Mean +/- SD trend plots (faceted by scenario), methods as colors
plot_metric_trends <- function(agg, mean_col, sd_col, ylab, file_stub) {
  d <- agg[!is.na(agg[[mean_col]]), , drop = FALSE]
  if (!nrow(d)) return(invisible(NULL))
  d$y_mean <- d[[mean_col]]
  d$ymin <- d[[mean_col]] - d[[sd_col]]
  d$ymax <- d[[mean_col]] + d[[sd_col]]
  p <- ggplot(d, aes(x = n_replicates, y = y_mean, color = method)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0.2, alpha = 0.7) +
    #facet_wrap(~ scenario, nrow = 1, scales = "free_y") +
    facet_wrap(~ scenario, nrow = 1) +
    scale_x_continuous(breaks = n_vec) +
    labs(
      title = paste0(ylab, " (mean +/- SD over ", n_mc, " MC draws)"),
      x = "Number of anchors (C+D IDRs)",
      y = ylab,
      color = "Method"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold", hjust = 0.5),
      strip.text = element_text(face = "bold")
    )
  # ggsave(
  #   filename = file.path(out_dir, paste0("trend_", file_stub, ".png")),
  #   plot = p, width = 12, height = 3.8, dpi = 140
  # )
  p
}

plot_metric_trends(
  agg_df, "spearman_vs_truth_mean", "spearman_vs_truth_sd",
  "Spearman vs Illumina truth", "spearman_vs_truth"
)
plot_metric_trends(
  agg_df, "pearson_vs_truth_mean", "pearson_vs_truth_sd",
  "Pearson vs Illumina truth", "pearson_vs_truth"
)
plot_metric_trends(
  agg_df, "bio_var_after_mean", "bio_var_after_sd",
  "Biology PVCA after", "bio_var_after"
)
plot_metric_trends(
  agg_df, "batch_var_after_mean", "batch_var_after_sd",
  "Batch PVCA after", "batch_var_after"
)
plot_metric_trends(
  agg_df, "rmse_after_mean", "rmse_after_sd",
  "Anchor RMSE after", "rmse_after"
)

# Console: top/bottom by mean Spearman (corrected methods)
corr_only <- agg_df[agg_df$method != "before", ]
corr_only <- corr_only[order(-corr_only$spearman_vs_truth_mean), ]
cat("\n=== Top 15 by mean Spearman vs Illumina truth ===\n")
print(head(corr_only[, c(
  "scenario", "n_replicates", "method", "n_mc",
  "spearman_vs_truth_mean", "spearman_vs_truth_sd",
  "bio_var_after_mean", "batch_var_after_mean"
)], 15), row.names = FALSE)

cat("\n=== Bottom 15 by mean Spearman vs Illumina truth ===\n")
print(tail(corr_only[, c(
  "scenario", "n_replicates", "method", "n_mc",
  "spearman_vs_truth_mean", "spearman_vs_truth_sd",
  "bio_var_after_mean", "batch_var_after_mean"
)], 15), row.names = FALSE)

message("Done. Wrote metrics and figures under ", out_dir)
message("Raw per-MC CSV: ", raw_path)
message("Mean/SD CSV:    ", agg_path)
