helper_simulate_batches <- function(n_genes = 80, n_per_batch = 6, n_batches = 3,
                                    seed = 1) {
  set.seed(seed)
  sample_id <- factor(rep(seq_len(n_per_batch), times = n_batches))
  batch <- factor(rep(paste0("B", seq_len(n_batches)), each = n_per_batch))
  counts <- matrix(
    rpois(n_genes * length(sample_id), lambda = 60),
    nrow = n_genes,
    dimnames = list(
      paste0("Gene", seq_len(n_genes)),
      paste0("S", seq_along(sample_id))
    )
  )
  mult <- setNames(seq(1, 2, length.out = n_batches), levels(batch))
  counts <- sweep(counts, 2, mult[as.character(batch)], `*`)
  list(counts = counts, batch = batch, sample_id = sample_id)
}

test_that("correct_shift mean and median return same dimensions", {
  sim <- helper_simulate_batches()
  out_mean <- correct_shift(
    sim$counts, sim$batch, sim$sample_id,
    center = "mean", input_type = "counts", verbose = FALSE
  )
  out_med <- correct_shift(
    sim$counts, sim$batch, sim$sample_id,
    center = "median", input_type = "counts", verbose = FALSE
  )
  expect_equal(dim(out_mean), dim(sim$counts))
  expect_equal(dim(out_med), dim(sim$counts))
  expect_equal(rownames(out_mean), rownames(sim$counts))
  expect_equal(colnames(out_mean), colnames(sim$counts))
})

test_that("anchor_correct shift matches correct_shift", {
  sim <- helper_simulate_batches()
  a <- anchor_correct(
    sim$counts, sim$batch, sim$sample_id,
    method = "shift", center = "mean",
    input_type = "counts", verbose = FALSE, round_counts = FALSE
  )
  b <- correct_shift(
    sim$counts, sim$batch, sim$sample_id,
    center = "mean", input_type = "counts",
    verbose = FALSE, round_counts = FALSE
  )
  expect_equal(a, b)
})

test_that("detect_input_type classifies integer counts", {
  m <- matrix(c(0, 1, 2, 10, 3, 4), nrow = 2)
  expect_equal(anchorCorrectR:::detect_input_type(m), "counts")
})

test_that("ref_batch leaves reference columns unchanged on log scale", {
  sim <- helper_simulate_batches()
  tf <- anchorCorrectR:::make_transform_cpm_log1p(sim$counts, input_type = "counts")
  X <- tf$forward(sim$counts)
  # work on log input for exact equality
  out <- correct_shift(
    X, sim$batch, sim$sample_id,
    center = "mean", input_type = "log",
    ref_batch = "B1", verbose = FALSE
  )
  cols_ref <- which(sim$batch == "B1")
  expect_equal(out[, cols_ref], X[, cols_ref])
})

test_that("replicate_combat correction returns finite matrix", {
  sim <- helper_simulate_batches(n_genes = 40)
  out <- correct_replicate_combat(
    sim$counts, sim$batch, sim$sample_id,
    input_type = "counts", verbose = FALSE, round_counts = FALSE
  )
  expect_equal(dim(out), dim(sim$counts))
  expect_true(all(is.finite(out)))
})

test_that("replicate_combat EB shrinks more when residual SE is larger", {
  set.seed(1)
  G <- 200
  gamma <- matrix(rnorm(G, 1.0, 0.5), ncol = 1)
  colnames(gamma) <- "B1"
  ss_low <- matrix(0.01, nrow = G, ncol = 1)
  ss_high <- matrix(4, nrow = G, ncol = 1)
  n <- matrix(5, nrow = G, ncol = 1)
  g_low <- anchorCorrectR:::.ebayes_shrink_location_se(
    gamma, ss_low, n, verbose = FALSE
  )
  g_high <- anchorCorrectR:::.ebayes_shrink_location_se(
    gamma, ss_high, n, verbose = FALSE
  )
  # Larger sampling variance => closer to prior mean (less dispersion)
  expect_lt(stats::sd(as.numeric(g_high)), stats::sd(as.numeric(g_low)))
})

test_that("replicate_combat reduces batch mean differences with many anchors", {
  set.seed(2)
  sim <- helper_simulate_batches(n_genes = 120, n_per_batch = 20, n_batches = 2)
  tf <- anchorCorrectR:::make_transform_cpm_log1p(sim$counts, input_type = "counts")
  before <- tf$forward(sim$counts)
  out <- correct_replicate_combat(
    sim$counts, sim$batch, sim$sample_id,
    input_type = "counts", ref_batch = "B1",
    verbose = FALSE, round_counts = FALSE
  )
  after <- tf$forward(out)
  batch_gap <- function(X, batch) {
    lev <- levels(batch)
    mean(abs(
      rowMeans(X[, batch == lev[1], drop = FALSE]) -
        rowMeans(X[, batch == lev[2], drop = FALSE])
    ))
  }
  # mean_only default: strong but not as aggressive as full L/S
  expect_lt(batch_gap(after, sim$batch), 0.5 * batch_gap(before, sim$batch))
})

test_that("whitespace in sample_id still yields real shift correction", {
  set.seed(11)
  G <- 40
  n <- 6
  batch <- factor(rep(c("A", "B"), each = n))
  sample_id <- factor(rep(seq_len(n), 2))
  x <- matrix(rnorm(G * (2 * n)), nrow = G)
  x[, batch == "B"] <- x[, batch == "B"] + 1
  colnames(x) <- paste0("S", seq_len(2 * n))
  # Trailing spaces on batch A only — previously created phantom anchors
  sample_id_ws <- factor(c(paste0(as.character(sample_id[batch == "A"]), " "),
                            as.character(sample_id[batch == "B"])))
  expect_warning(
    out_ws <- correct_shift(
      x, batch, sample_id_ws,
      input_type = "log", verbose = FALSE, round_counts = FALSE
    ),
    "whitespace"
  )
  out_ok <- correct_shift(
    x, batch, sample_id,
    input_type = "log", verbose = FALSE, round_counts = FALSE
  )
  expect_gt(max(abs(out_ws - x)), 0.1)
  expect_equal(out_ws, out_ok, tolerance = 1e-10)
})

test_that("no-anchor batch stays unchanged with ref_batch", {
  set.seed(12)
  G <- 30
  batch <- factor(c(rep("A", 5), rep("B", 5), rep("C", 5)))
  sample_id <- factor(c(1:5, 1:5, 6:10))
  x <- matrix(rnorm(G * 15), nrow = G)
  x[, batch == "B"] <- x[, batch == "B"] + 1
  colnames(x) <- paste0("S", seq_len(15))
  suppressWarnings({
    out <- correct_shift(
      x, batch, sample_id,
      input_type = "log", ref_batch = "A",
      verbose = FALSE, round_counts = FALSE
    )
  })
  expect_equal(out[, batch == "C"], x[, batch == "C"])
  expect_equal(out[, batch == "A"], x[, batch == "A"])
  expect_gt(mean(abs(out[, batch == "B"] - x[, batch == "B"])), 0.1)
})

test_that("knn fallback orientation matches FNN when available", {
  skip_if_not_installed("FNN")
  set.seed(13)
  pcs_b <- matrix(rnorm(40), nrow = 10, ncol = 4)
  pcs_a <- pcs_b + matrix(rnorm(40, sd = 0.05), nrow = 10, ncol = 4)
  with_fnn <- anchorCorrectR:::.knn_jaccard(pcs_b, pcs_a, k = 3)
  d1 <- as.matrix(stats::dist(pcs_b))
  kn_apply <- t(apply(d1, 1, function(row) order(row)[2:4]))
  kn_fnn <- FNN::get.knn(pcs_b, k = 3)$nn.index
  expect_equal(unname(kn_apply), unname(kn_fnn))
  expect_true(is.finite(with_fnn))
  expect_gte(with_fnn, 0)
  expect_lte(with_fnn, 1)
})

test_that("replicate_combat freezes no-anchor batch with ref_batch", {
  set.seed(14)
  G <- 40
  batch <- factor(c(rep("A", 6), rep("B", 6), rep("C", 6)))
  sample_id <- factor(c(1:6, 1:6, 7:12))
  x <- matrix(rnorm(G * 18), nrow = G)
  x[, batch == "B"] <- x[, batch == "B"] + 1
  colnames(x) <- paste0("S", seq_len(18))
  suppressWarnings({
    out <- correct_replicate_combat(
      x, batch, sample_id,
      input_type = "log", ref_batch = "A",
      verbose = FALSE, round_counts = FALSE
    )
  })
  expect_equal(out[, batch == "C"], x[, batch == "C"])
  expect_equal(out[, batch == "A"], x[, batch == "A"])
})

test_that("replicate_combat respects ref_batch on log scale", {
  sim <- helper_simulate_batches(n_genes = 50, n_per_batch = 8, n_batches = 2)
  tf <- anchorCorrectR:::make_transform_cpm_log1p(sim$counts, input_type = "counts")
  X <- tf$forward(sim$counts)
  out_log <- correct_replicate_combat(
    X, sim$batch, sim$sample_id,
    input_type = "log", ref_batch = "B1",
    verbose = FALSE
  )
  expect_equal(out_log[, sim$batch == "B1"], X[, sim$batch == "B1"])
})

test_that("anchor_correct replicate_combat matches direct call", {
  sim <- helper_simulate_batches(n_genes = 30, n_per_batch = 6, n_batches = 2)
  a <- anchor_correct(
    sim$counts, sim$batch, sim$sample_id,
    method = "replicate_combat", input_type = "counts",
    verbose = FALSE, round_counts = FALSE
  )
  b <- correct_replicate_combat(
    sim$counts, sim$batch, sim$sample_id,
    input_type = "counts",
    verbose = FALSE, round_counts = FALSE
  )
  expect_equal(a, b)
})

test_that("replicate_combat mean_only and median center run", {
  sim <- helper_simulate_batches(n_genes = 40, n_per_batch = 8, n_batches = 2)
  out_ls <- correct_replicate_combat(
    sim$counts, sim$batch, sim$sample_id,
    input_type = "counts", mean_only = FALSE,
    verbose = FALSE, round_counts = FALSE
  )
  out_med <- correct_replicate_combat(
    sim$counts, sim$batch, sim$sample_id,
    input_type = "counts", center = "median",
    verbose = FALSE, round_counts = FALSE
  )
  expect_true(all(is.finite(out_ls)))
  expect_true(all(is.finite(out_med)))
  expect_false(isTRUE(all.equal(out_ls, out_med, tolerance = 1e-8)))
})
