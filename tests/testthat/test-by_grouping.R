test_that("is_composed ignores dot-prefixed dplyr arguments", {
  is_composed <- tidySummarizedExperiment:::is_composed

  expect_false(is_composed("mutate", mean_c = mean(counts), .by = .sample))
  expect_false(is_composed("mutate", c2 = counts + 1, .keep = "used"))
  expect_false(is_composed("mutate", c2 = counts + 1, .before = condition))
  expect_false(is_composed("filter", counts > mean(counts), .by = .sample))
  expect_false(is_composed("filter", condition == "treated", .preserve = FALSE))

  expect_true(is_composed("mutate", a = counts + 1, b = counts + 2))
  expect_true(is_composed("mutate", a = counts + 1, b = counts + 2, .by = .sample))
  expect_true(is_composed("mutate", .a = counts + 1, .b = counts + 2))
  expect_true(is_composed("filter", counts > 0, condition == "treated"))
})

test_that("mutate() supports .by grouping without infinite recursion", {
  data(pasilla)
  se <- pasilla[1:25, ]

  # Sample-level grouped summary -> stored cleanly in SE
  res_sample <- se |> dplyr::mutate(mean_c = mean(counts), .by = .sample)
  expect_s4_class(res_sample, "SummarizedExperiment")
  expected_sample <- se |>
    as_tibble() |>
    dplyr::mutate(mean_c = mean(counts), .by = .sample)
  expect_equal(res_sample |> as_tibble() |> dplyr::pull(mean_c), expected_sample$mean_c)

  # Feature x sample grouped transformation -> new assay matching dplyr exactly
  res_centered <- se |> dplyr::mutate(centered = counts - mean(counts), .by = .sample)
  expect_s4_class(res_centered, "SummarizedExperiment")
  expect_true("centered" %in% assayNames(res_centered))
  expected_centered <- se |>
    as_tibble() |>
    dplyr::mutate(centered = counts - mean(counts), .by = .sample)
  expect_equal(res_centered |> as_tibble() |> dplyr::pull(centered), expected_centered$centered)

  # Multi-column .by and multi-expression mutate with .by
  res_multi <- se |>
    dplyr::mutate(
      mean_c = mean(counts),
      max_c = max(counts),
      .by = c(condition, type)
    )
  expect_s4_class(res_multi, "SummarizedExperiment")
  expected_multi <- se |>
    as_tibble() |>
    dplyr::mutate(
      mean_c = mean(counts),
      max_c = max(counts),
      .by = c(condition, type)
    )
  expect_equal(res_multi |> as_tibble() |> dplyr::pull(mean_c), expected_multi$mean_c)
  expect_equal(res_multi |> as_tibble() |> dplyr::pull(max_c), expected_multi$max_c)

  # Feature-level grouping with .by = .feature
  res_feat <- se |> dplyr::mutate(mean_f = mean(counts), .by = .feature)
  expect_s4_class(res_feat, "SummarizedExperiment")
  expected_feat <- se |>
    as_tibble() |>
    dplyr::mutate(mean_f = mean(counts), .by = .feature)
  expect_equal(res_feat |> as_tibble() |> dplyr::pull(mean_f), expected_feat$mean_f)

  # Explicit .by = NULL and dot-prefixed user column names work cleanly
  res_by_null <- se |> dplyr::mutate(c2 = counts + 1, .by = NULL)
  expect_s4_class(res_by_null, "SummarizedExperiment")
  expect_true("c2" %in% assayNames(res_by_null))

  res_dot_cols <- se |> dplyr::mutate(.a = counts + 1, .b = counts + 2)
  expect_s4_class(res_dot_cols, "SummarizedExperiment")
  expect_true(all(c(".a", ".b") %in% assayNames(res_dot_cols)))

  # .keep = "used" drops key columns and falls back to a tibble cleanly
  res_keep <- suppressMessages(se |> dplyr::mutate(c2 = counts + 1, .keep = "used"))
  expect_s3_class(res_keep, "tbl_df")
  expect_equal(colnames(res_keep), c("counts", "c2"))
})

test_that("filter() supports .by grouping without infinite recursion", {
  data(pasilla)
  se <- pasilla[1:25, ]

  # Non-rectangular per-sample filter -> falls back to tibble matching dplyr
  res_filt <- suppressMessages(
    se |> dplyr::filter(counts > mean(counts), .by = .sample)
  )
  expect_s3_class(res_filt, "tbl_df")
  expected_filt <- se |>
    as_tibble() |>
    dplyr::filter(counts > mean(counts), .by = .sample)
  expect_equal(res_filt$.feature, expected_filt$.feature)
  expect_equal(res_filt$.sample, expected_filt$.sample)

  # Multi-predicate filter with .by evaluates predicates simultaneously (not sequentially)
  res_multi <- suppressMessages(
    se |> dplyr::filter(counts > mean(counts), counts < max(counts), .by = .sample)
  )
  expected_multi <- se |>
    as_tibble() |>
    dplyr::filter(counts > mean(counts), counts < max(counts), .by = .sample)
  expect_equal(res_multi$.feature, expected_multi$.feature)
  expect_equal(res_multi$.sample, expected_multi$.sample)

  # Rectangular grouped filter preserves SummarizedExperiment
  se_scored <- se
  colData(se_scored)$score <- seq_len(ncol(se_scored))
  res_rect <- se_scored |>
    dplyr::filter(score == max(score), .by = condition)
  expect_s4_class(res_rect, "SummarizedExperiment")
  expect_equal(nrow(res_rect), nrow(se_scored))
  expect_equal(ncol(res_rect), length(unique(se_scored$condition)))

  # Zero-row grouped filter and explicit .by = NULL
  res_empty <- se |> dplyr::filter(counts < -1, .by = .sample)
  expect_s4_class(res_empty, "SummarizedExperiment")
  expect_equal(dim(res_empty), c(0L, 0L))

  res_by_null <- se |> dplyr::filter(condition == "treated", .by = NULL)
  expect_s4_class(res_by_null, "SummarizedExperiment")
  expect_equal(ncol(res_by_null), sum(se$condition == "treated"))
})
