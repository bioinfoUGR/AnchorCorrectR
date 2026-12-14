#!/usr/bin/env Rscript
# Patch README.md metric tables / example code / figure refs from analysis CSVs.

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

    batch_cells <- bold_best(arrow_col(sub$batch_var_before, sub$batch_var_after),
                             sub$batch_var_after, TRUE)
    bio_cells <- bold_best(arrow_col(sub$bio_var_before, sub$bio_var_after),
                           sub$bio_var_after, FALSE)
    rmse_cells <- bold_best(arrow_col(sub$rmse_before, sub$rmse_after),
                            sub$rmse_after, TRUE)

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

    batch_cells <- bold_best(arrow_col(sub$batch_var_before, sub$batch_var_after),
                             sub$batch_var_after, TRUE)
    bio_cells <- bold_best(arrow_col(sub$bio_var_before, sub$bio_var_after),
                           sub$bio_var_after, FALSE)
    rmse_cells <- bold_best(arrow_col(sub$rmse_before, sub$rmse_after),
                            sub$rmse_after, TRUE)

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

txt <- replace_metrics_table(txt, "^\\|\\s*Scenario\\s*\\|\\s*Method", build_scenario_table(sum_df))
txt <- replace_metrics_table(txt, "^\\|\\s*n\\s*\\|\\s*Method", build_nrep_table(nrep_df))

# Normalize example code to shift + replicate_combat + combatseq
txt <- gsub("out_combat_imp", "out_rep", txt, fixed = TRUE)
txt <- gsub("out_new_aware", "out_rep", txt, fixed = TRUE)
txt <- gsub("combat_improved", "replicate_combat", txt, fixed = TRUE)
txt <- gsub("new_aware_combat", "replicate_combat", txt, fixed = TRUE)

# Replace legacy out_combat block with out_rep if needed
if (any(grepl('method = "combat"', txt)) && !any(grepl('method = "replicate_combat"', txt))) {
  txt <- gsub('method = "combat"', 'method = "replicate_combat"', txt, fixed = TRUE)
}
if (any(grepl("^out_combat <-", txt)) && !any(grepl("^out_rep <-", txt))) {
  txt <- gsub("^out_combat <-", "out_rep <-", txt)
}
txt <- gsub("assess\\(out_combat\\)", "assess(out_rep)", txt)
txt <- gsub("assess\\(out_combat_imp\\)", "assess(out_rep)", txt)

# Clean run_names to the three-method set
for (k in seq_along(txt)) {
  if (grepl("run_names = c\\(", txt[k]) && grepl("shift", txt[k])) {
    txt[k] <- '  run_names = c("shift", "replicate_combat", "combatseq")'
  }
  if (grepl("assess\\(out_shift\\).*assess\\(out_combatseq\\)", txt[k])) {
    txt[k] <- "  assess(out_shift), assess(out_rep), assess(out_combatseq),"
  }
}

# Drop duplicate out_rep if both combat and replicate exist
i_combat <- grep("^out_combat <-", txt)
i_rep <- grep("^out_rep <-", txt)
if (length(i_combat) && length(i_rep)) {
  # remove out_combat block (3 lines typically)
  j <- i_combat[1]
  while (j <= length(txt) && !grepl("verbose = FALSE\\)", txt[j])) j <- j + 1L
  txt <- txt[-seq.int(i_combat[1], j)]
}

# Figure refs
txt <- gsub(
  "mds_balanced_combat_improved.png",
  "mds_balanced_replicate_combat.png",
  txt,
  fixed = TRUE
)
txt <- gsub(
  "mds_balanced_combat.png",
  "mds_balanced_replicate_combat.png",
  txt,
  fixed = TRUE
)
txt <- gsub(
  "![MDS balanced improved ComBat]",
  "![MDS balanced Replicate ComBat]",
  txt,
  fixed = TRUE
)
txt <- gsub(
  "![MDS balanced anchor-aware ComBat]",
  "![MDS balanced Replicate ComBat]",
  txt,
  fixed = TRUE
)
txt <- gsub(
  "![MDS balanced new-aware ComBat]",
  "![MDS balanced Replicate ComBat]",
  txt,
  fixed = TRUE
)

# Ensure balanced MDS includes replicate_combat figure after shift
if (!any(grepl("mds_balanced_replicate_combat\\.png", txt))) {
  idx <- grep("^!\\[MDS balanced shift\\]", txt)
  if (length(idx) == 1L) {
    insert_fig <- c(
      "",
      "![MDS balanced Replicate ComBat](man/figures/readme/mds_balanced_replicate_combat.png)"
    )
    txt <- c(txt[seq_len(idx)], insert_fig, txt[(idx + 1L):length(txt)])
  }
}

# Remove leftover combat/improved MDS lines that no longer exist as methods
drop_re <- c(
  "mds_balanced_combat\\.png",
  "mds_balanced_combat_improved\\.png",
  "mds_balanced_new_aware_combat\\.png"
)
keep <- rep(TRUE, length(txt))
for (re in drop_re) {
  keep[grepl(re, txt) & !grepl("replicate_combat", txt)] <- FALSE
}
txt <- txt[keep]

strg <- sum_df[sum_df$scenario == "strong", ]
conf <- sum_df[sum_df$scenario == "confounded", ]
n2 <- nrep_df[as.integer(nrep_df$n_replicates) == 2L, ]

bullet_block <- c(
  "- **Balanced / mild:** all methods cut batch variance; `ComBat_seq` typically strongest on batch but lowest kNN Jaccard; **Replicate ComBat** removes only replicate-supported shift.",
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

for (k in seq_along(txt)) {
  if (grepl("ComBat vs ComBat_seq at n = 2", txt[k]) ||
      grepl("improved ComBat vs ComBat_seq at n = 2", txt[k]) ||
      grepl("anchor-aware.*vs ComBat_seq at n = 2", txt[k])) {
    txt[k] <- "**Replicate ComBat vs ComBat_seq at n = 2** (overall title + per-panel titles):"
  }
  if (grepl("mds_strong_nrep2_combat_vs_combatseq\\.png", txt[k])) {
    txt[k] <- "![MDS Replicate ComBat vs ComBat_seq at 2 replicates](man/figures/readme/mds_strong_nrep2_combat_vs_combatseq.png)"
  }
}

writeLines(txt, readme_path)
message("Patched README.md from ", basename(sum_path), " and ", basename(nrep_path))
