#!/usr/bin/env Rscript
# Patch README.md metric tables / takeaways from analysis CSVs.

root <- if (file.exists("README.md")) {
  normalizePath(".")
} else {
  stop("Run from package root (README.md not found)")
}

out_dir <- file.path(root, "man", "figures", "readme")
readme_path <- file.path(root, "README.md")
txt <- readLines(readme_path, warn = FALSE)

method_display <- c(
  shift = "shift",
  replicate_combat = "Replicate ComBat",
  combatseq = "ComBat_seq"
)

fmt3 <- function(x) sprintf("%.3f", as.numeric(x))

bold_best <- function(values, after, lower_is_better = TRUE) {
  after <- as.numeric(after)
  if (lower_is_better) {
    win <- which(abs(after - min(after, na.rm = TRUE)) < 1e-12)
  } else {
    win <- which(abs(after - max(after, na.rm = TRUE)) < 1e-12)
  }
  out <- values
  for (i in win) {
    out[i] <- sub("→ ([0-9.]+)$", "→ **\\1**", out[i])
  }
  out
}

arrow_col <- function(before, after) {
  paste0(fmt3(before), " → ", fmt3(after))
}

build_scenario_table <- function(df) {
  scenarios <- c("balanced", "mild", "strong", "confounded")
  methods <- c("shift", "replicate_combat", "combatseq")
  df$method <- as.character(df$method)
  df$scenario <- as.character(df$scenario)

  lines <- c(
    "| Scenario   | Method        | Batch before → after | Biology before → after | RMSE before → after | kNN   | HVG   |",
    "| ---------- | ------------- | -------------------- | ---------------------- | ------------------- | ----- | ----- |"
  )

  for (sc in scenarios) {
    sub <- df[df$scenario == sc, , drop = FALSE]
    sub <- sub[match(methods, sub$method), , drop = FALSE]
    stopifnot(all(!is.na(sub$method)))

    batch_cells <- bold_best(
      arrow_col(sub$batch_var_before, sub$batch_var_after),
      sub$batch_var_after, TRUE
    )
    bio_cells <- bold_best(
      arrow_col(sub$bio_var_before, sub$bio_var_after),
      sub$bio_var_after, FALSE
    )
    rmse_cells <- bold_best(
      arrow_col(sub$rmse_before, sub$rmse_after),
      sub$rmse_after, TRUE
    )

    for (i in seq_len(nrow(sub))) {
      lines <- c(lines, sprintf(
        "| %-10s | %-13s | %-20s | %-22s | %-19s | %s | %s |",
        sc, method_display[[sub$method[i]]],
        batch_cells[i], bio_cells[i], rmse_cells[i],
        fmt3(sub$knn_jaccard[i]), fmt3(sub$hvg_overlap[i])
      ))
    }
  }
  paste(lines, collapse = "\n")
}

build_nrep_table <- function(df) {
  methods <- c("shift", "replicate_combat", "combatseq")
  df$method <- as.character(df$method)
  n_levels <- sort(unique(as.integer(df$n_replicates)))

  lines <- c(
    "| n          | Method        | Batch before → after | Biology before → after | RMSE before → after | kNN   | HVG   |",
    "| ---------- | ------------- | -------------------- | ---------------------- | ------------------- | ----- | ----- |"
  )

  for (n in n_levels) {
    sub <- df[as.integer(df$n_replicates) == n, , drop = FALSE]
    sub <- sub[match(methods, sub$method), , drop = FALSE]
    stopifnot(all(!is.na(sub$method)))
    n_lab <- sprintf("%d (%dC+%dD)", n, sub$n_C[1], sub$n_D[1])

    batch_cells <- bold_best(
      arrow_col(sub$batch_var_before, sub$batch_var_after),
      sub$batch_var_after, TRUE
    )
    bio_cells <- bold_best(
      arrow_col(sub$bio_var_before, sub$bio_var_after),
      sub$bio_var_after, FALSE
    )
    rmse_cells <- bold_best(
      arrow_col(sub$rmse_before, sub$rmse_after),
      sub$rmse_after, TRUE
    )

    for (i in seq_len(nrow(sub))) {
      lines <- c(lines, sprintf(
        "| %-10s | %-13s | %-20s | %-22s | %-19s | %s | %s |",
        n_lab, method_display[[sub$method[i]]],
        batch_cells[i], bio_cells[i], rmse_cells[i],
        fmt3(sub$knn_jaccard[i]), fmt3(sub$hvg_overlap[i])
      ))
    }
  }
  paste(lines, collapse = "\n")
}

replace_metrics_table <- function(lines, table_start_re, table_md) {
  tstart <- grep(table_start_re, lines)
  if (length(tstart) < 1L) stop("Metrics table not found: ", table_start_re)
  tstart <- tstart[1]
  tend <- tstart
  while (tend <= length(lines) && grepl("^\\|", lines[tend])) tend <- tend + 1L
  tend <- tend - 1L
  table_lines <- strsplit(table_md, "\n", fixed = TRUE)[[1]]
  c(lines[seq_len(tstart - 1L)], table_lines, lines[(tend + 1L):length(lines)])
}

sum_path <- file.path(out_dir, "summary_metrics.csv")
nrep_path <- file.path(out_dir, "summary_metrics_nreplicates_strong.csv")
stopifnot(file.exists(sum_path), file.exists(nrep_path))

sum_df <- read.csv(sum_path, stringsAsFactors = FALSE)
nrep_df <- read.csv(nrep_path, stringsAsFactors = FALSE)

txt <- replace_metrics_table(
  txt, "^\\|\\s*Scenario\\s*\\|\\s*Method", build_scenario_table(sum_df)
)
txt <- replace_metrics_table(
  txt, "^\\|\\s*n\\s*\\|\\s*Method", build_nrep_table(nrep_df)
)

strg <- sum_df[sum_df$scenario == "strong", ]
conf <- sum_df[sum_df$scenario == "confounded", ]
n2 <- nrep_df[as.integer(nrep_df$n_replicates) == 2L, ]

bullet_block <- c(
  "- **Balanced / mild:** all methods cut batch variance; `ComBat_seq` typically strongest on batch but lowest kNN Jaccard.",
  sprintf(
    "- **Strong:** shift / Replicate ComBat keep or raise biology variance; `ComBat_seq` often drops it (e.g. %.3f → %.3f).",
    strg$bio_var_before[strg$method == "combatseq"][1],
    strg$bio_var_after[strg$method == "combatseq"][1]
  ),
  sprintf(
    "- **Confounded:** PVCA remains high (~%.2f) for everyone; C/D RMSE still improves.",
    mean(conf$batch_var_after)
  )
)

b0 <- grep("^- \\*\\*Balanced / mild:\\*\\*", txt)
b1 <- grep("^- \\*\\*Strong:\\*\\*", txt)
b2 <- grep("^- \\*\\*Confounded:\\*\\*", txt)
if (length(b0) >= 1L && length(b1) >= 1L && length(b2) >= 1L) {
  i0 <- b0[1]
  if (b1[1] == i0 + 1L && b2[1] == i0 + 2L) {
    txt[i0] <- bullet_block[1]
    txt[i0 + 1L] <- bullet_block[2]
    txt[i0 + 2L] <- bullet_block[3]
  }
}

n2_line <- grep("At \\*\\*n = 2 \\(1C\\+1D\\)\\*\\*", txt)
if (length(n2_line) >= 1L) {
  bio_cs <- n2$bio_var_after[n2$method == "combatseq"][1]
  bio_bef <- n2$bio_var_before[n2$method == "combatseq"][1]
  txt[n2_line[1]] <- sprintf(
    "At **n = 2 (1C+1D)** `ComBat_seq` collapses biology (%.3f → %.3f); shift / Replicate ComBat remain more stable. By **n = 10** the anchor methods converge; however, `ComBat_seq` still appears to overcorrect batch effect at the expense of reducing the confounded biology variance.",
    bio_bef, bio_cs
  )
}

writeLines(txt, readme_path)
message("Patched README.md from ", basename(sum_path), " and ", basename(nrep_path))
