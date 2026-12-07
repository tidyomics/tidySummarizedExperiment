test_that("slice() supports multi-column .by grouping", {
  data(pasilla)

  res <- pasilla |> dplyr::slice(1, .by = c(condition, type))
  expect_s4_class(res, "SummarizedExperiment")
  expect_equal(nrow(res), 1)
  expect_equal(ncol(res), nrow(unique(as.data.frame(colData(pasilla)[, c("condition", "type")]))))

  res_with_key <- pasilla |> dplyr::slice(1:2, .by = c(.sample, condition))
  expect_s4_class(res_with_key, "SummarizedExperiment")
  expect_equal(dim(res_with_key), c(2L, ncol(pasilla)))
})

test_that("slice_head() and slice_tail() work with by grouping on SummarizedExperiment", {
  data(pasilla)

  res_head <- pasilla |> dplyr::slice_head(n = 3, by = .sample)
  expect_s4_class(res_head, "SummarizedExperiment")
  expect_equal(dim(res_head), c(3L, ncol(pasilla)))
  expect_equal(rownames(res_head), head(rownames(pasilla), 3))

  res_tail <- pasilla |> dplyr::slice_tail(n = 3, by = .sample)
  expect_s4_class(res_tail, "SummarizedExperiment")
  expect_equal(dim(res_tail), c(3L, ncol(pasilla)))
  expect_equal(rownames(res_tail), tail(rownames(pasilla), 3))

  res_head_feat <- pasilla[1:20, ] |> dplyr::slice_head(n = 2, by = .feature)
  expect_s4_class(res_head_feat, "SummarizedExperiment")
  expect_equal(dim(res_head_feat), c(20L, 2L))
  expect_equal(colnames(res_head_feat), head(colnames(pasilla), 2))

  res_empty <- pasilla |> dplyr::slice_head(n = 0, by = .sample)
  expect_s4_class(res_empty, "SummarizedExperiment")
  expect_equal(dim(res_empty), c(0L, 0L))

  res_zero_rows <- pasilla[0, ] |> dplyr::slice_head(n = 2, by = .sample)
  expect_s4_class(res_zero_rows, "SummarizedExperiment")
  expect_equal(dim(res_zero_rows), c(0L, 0L))
})

test_that("slice_min() and slice_max() work with and without by grouping", {
  data(pasilla)
  se_small <- pasilla[1:50, ]

  # Per-sample top genes by counts are non-rectangular -> tibble fallback
  res_max <- suppressMessages(
    se_small |> dplyr::slice_max(counts, n = 2, by = .sample, with_ties = FALSE)
  )
  expect_s3_class(res_max, "tbl_df")
  expect_equal(nrow(res_max), 2 * ncol(se_small))
  expected_max <- se_small |>
    as_tibble() |>
    dplyr::slice_max(counts, n = 2, by = .sample, with_ties = FALSE)
  expect_equal(res_max$.feature, expected_max$.feature)
  expect_equal(res_max$.sample, expected_max$.sample)

  res_min <- suppressMessages(
    se_small |> dplyr::slice_min(counts, n = 2, by = .sample, with_ties = FALSE)
  )
  expect_s3_class(res_min, "tbl_df")
  expect_equal(nrow(res_min), 2 * ncol(se_small))

  # Ungrouped slice_max works cleanly (preserves SE if rectangular, tibble otherwise)
  res_ungrouped <- suppressMessages(
    se_small |> dplyr::slice_max(counts, n = 5, with_ties = FALSE)
  )
  expect_equal(nrow(as_tibble(res_ungrouped)), 5)

  res_ungrouped_large <- suppressMessages(
    se_small |> dplyr::slice_max(counts, n = 10, with_ties = FALSE)
  )
  expect_s3_class(res_ungrouped_large, "tbl_df")
  expect_equal(nrow(res_ungrouped_large), 10)

  # Grouping by colData with a feature-level tie-breaking order returns SE when rectangular
  se_scored <- se_small
  colData(se_scored)$score <- seq_len(ncol(se_scored))
  res_rect <- se_scored |>
    dplyr::slice_max(score, n = 1, by = c(.feature, condition), with_ties = FALSE)
  expect_s4_class(res_rect, "SummarizedExperiment")
  expect_equal(nrow(res_rect), nrow(se_scored))
  expect_equal(ncol(res_rect), length(unique(se_scored$condition)))
})

test_that("slice_sample() works with by grouping, weight_by, and replace", {
  data(pasilla)
  se_small <- pasilla[1:50, ]

  set.seed(42)
  res_samp <- suppressMessages(
    se_small |> dplyr::slice_sample(n = 2, by = .sample)
  )
  expect_equal(nrow(as_tibble(res_samp)), 2 * ncol(se_small))

  set.seed(42)
  res_weighted <- suppressMessages(
    se_small |> dplyr::slice_sample(n = 2, by = .sample, weight_by = counts + 1)
  )
  expect_equal(nrow(as_tibble(res_weighted)), 2 * ncol(se_small))

  set.seed(42)
  res_rep <- suppressMessages(
    se_small[1:2, 1:2] |> dplyr::slice_sample(n = 5, by = .sample, replace = TRUE)
  )
  expect_s3_class(res_rep, "tbl_df")
  expect_equal(nrow(res_rep), 10)
})
