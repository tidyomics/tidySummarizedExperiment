test_that("mutate() supports .by grouping and uses fast paths when possible", {
  data(pasilla)
  se <- pasilla[1:25, ]

  # Sample-level assay summary -> tibble fallback, stored cleanly in SE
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

  # Pure colData .by uses fast coldata_only path
  se_scored <- se
  SummarizedExperiment::colData(se_scored)$score <- seq_len(ncol(se_scored))
  res_cd <- se_scored |> dplyr::mutate(mean_score = mean(score), .by = condition)
  expect_s4_class(res_cd, "SummarizedExperiment")
  expect_equal(S4Vectors::metadata(res_cd)$latest_mutate_scope_report$scope, "coldata_only")
  expected_cd <- as.data.frame(SummarizedExperiment::colData(se_scored)) |>
    dplyr::mutate(mean_score = mean(score), .by = condition)
  expect_equal(SummarizedExperiment::colData(res_cd)$mean_score, expected_cd$mean_score)

  # Pure rowData .by uses fast rowdata_only path
  se_rd <- se
  SummarizedExperiment::rowData(se_rd)$grp <- rep(c("A", "B"), length.out = nrow(se_rd))
  SummarizedExperiment::rowData(se_rd)$val <- seq_len(nrow(se_rd))
  res_rd <- se_rd |> dplyr::mutate(mean_val = mean(val), .by = grp)
  expect_s4_class(res_rd, "SummarizedExperiment")
  expect_equal(S4Vectors::metadata(res_rd)$latest_mutate_scope_report$scope, "rowdata_only")
  expected_rd <- as.data.frame(SummarizedExperiment::rowData(se_rd)) |>
    dplyr::mutate(mean_val = mean(val), .by = grp)
  expect_equal(SummarizedExperiment::rowData(res_rd)$mean_val, expected_rd$mean_val)

  # Explicit .by = NULL and dot-prefixed user column names work cleanly
  res_by_null <- se |> dplyr::mutate(c2 = counts + 1, .by = NULL)
  expect_s4_class(res_by_null, "SummarizedExperiment")
  expect_true("c2" %in% assayNames(res_by_null))

  res_dot_cols <- se |> dplyr::mutate(.a = counts + 1, .b = counts + 2)
  expect_s4_class(res_dot_cols, "SummarizedExperiment")
  expect_true(all(c(".a", ".b") %in% assayNames(res_dot_cols)))
})

test_that("filter() supports .by grouping and uses fast paths when possible", {
  data(pasilla)
  se <- pasilla[1:25, ]

  # Non-rectangular per-sample assay filter -> falls back to tibble matching dplyr
  res_filt <- suppressMessages(
    se |> dplyr::filter(counts > mean(counts), .by = .sample)
  )
  expect_s3_class(res_filt, "tbl_df")
  expected_filt <- se |>
    as_tibble() |>
    dplyr::filter(counts > mean(counts), .by = .sample)
  expect_equal(res_filt$.feature, expected_filt$.feature)
  expect_equal(res_filt$.sample, expected_filt$.sample)

  # Multi-predicate filter with .by evaluates predicates simultaneously
  res_multi <- suppressMessages(
    se |> dplyr::filter(counts > mean(counts), counts < max(counts), .by = .sample)
  )
  expected_multi <- se |>
    as_tibble() |>
    dplyr::filter(counts > mean(counts), counts < max(counts), .by = .sample)
  expect_equal(res_multi$.feature, expected_multi$.feature)
  expect_equal(res_multi$.sample, expected_multi$.sample)

  # Pure colData .by uses fast coldata_only path and preserves SummarizedExperiment
  se_scored <- se
  SummarizedExperiment::colData(se_scored)$score <- seq_len(ncol(se_scored))
  res_rect <- se_scored |>
    dplyr::filter(score == max(score), .by = condition)
  expect_s4_class(res_rect, "SummarizedExperiment")
  expect_equal(S4Vectors::metadata(res_rect)$latest_filter_scope_report$scope, "coldata_only")
  expect_equal(nrow(res_rect), nrow(se_scored))
  expect_equal(ncol(res_rect), length(unique(se_scored$condition)))

  # Pure rowData .by uses fast rowdata_only path
  se_rd <- se
  SummarizedExperiment::rowData(se_rd)$grp <- rep(c("A", "B"), length.out = nrow(se_rd))
  SummarizedExperiment::rowData(se_rd)$val <- seq_len(nrow(se_rd))
  res_rd <- se_rd |> dplyr::filter(val == max(val), .by = grp)
  expect_s4_class(res_rd, "SummarizedExperiment")
  expect_equal(S4Vectors::metadata(res_rd)$latest_filter_scope_report$scope, "rowdata_only")
  expect_equal(nrow(res_rd), 2L)
  expect_equal(ncol(res_rd), ncol(se_rd))

  # Tidyselect .by works cleanly
  res_ts <- se_scored |> dplyr::filter(score == max(score), .by = tidyselect::starts_with("cond"))
  expect_s4_class(res_ts, "SummarizedExperiment")
  expect_equal(colnames(res_ts), colnames(res_rect))

  # Zero-row grouped filter and explicit .by = NULL
  res_empty <- se |> dplyr::filter(counts < -1, .by = .sample)
  expect_s4_class(res_empty, "SummarizedExperiment")
  expect_equal(dim(res_empty), c(0L, 0L))

  res_by_null <- se |> dplyr::filter(condition == "treated", .by = NULL)
  expect_s4_class(res_by_null, "SummarizedExperiment")
  expect_equal(ncol(res_by_null), sum(se$condition == "treated"))
})
