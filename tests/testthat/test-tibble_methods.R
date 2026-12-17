test_that("as_tibble() matches legacy output on standard flat SummarizedExperiment", {
    data(pasilla)
    se <- pasilla[1:10, ]

    tbl <- as_tibble(se)
    expect_s3_class(tbl, "tbl_df")
    expect_equal(nrow(tbl), nrow(se) * ncol(se))
    expect_true(all(c(".feature", ".sample", "counts", "condition", "type") %in% colnames(tbl)))
    expect_equal(unique(tbl$.sample), colnames(se))
    expect_equal(unique(tbl$.feature), rownames(se))
})

test_that("as_tibble() and subset_sample_data() preserve nested colData columns", {
    data(pasilla)
    se <- pasilla[1:5, ]
    n_s <- ncol(se)

    colData(se)$tcr_cdr3 <- IRanges::CharacterList(lapply(seq_len(n_s), function(i) {
        c(paste0("CASS", i, "A"), paste0("CASS", i, "B"))
    }))
    colData(se)$tcr_table <- IRanges::SplitDataFrameList(lapply(seq_len(n_s), function(i) {
        if (i == 3L) {
            S4Vectors::DataFrame(cdr3 = character(0), v_gene = character(0))
        } else {
            S4Vectors::DataFrame(cdr3 = paste0("CASS", i), v_gene = paste0("TRBV", i))
        }
    }))
    colData(se)$tcr_nested <- S4Vectors::DataFrame(
        chain = rep("TRB", n_s),
        clonotype = seq_len(n_s)
    )
    colData(se)$rle_group <- S4Vectors::Rle(rep(c("A", "B"), length.out = n_s))
    colData(se)$rle_fct <- S4Vectors::Rle(factor(rep(c("a", "b"), length.out = n_s)))

    # subset_sample_data() preserves nested types directly
    s_tbl <- subset_sample_data(se)
    expect_s3_class(s_tbl, "tbl_df")
    expect_equal(nrow(s_tbl), n_s)
    expect_type(s_tbl$tcr_cdr3, "list")
    expect_equal(s_tbl$tcr_cdr3[[1]], c("CASS1A", "CASS1B"))
    expect_type(s_tbl$tcr_table, "list")
    expect_s3_class(s_tbl$tcr_table[[2]], "tbl_df")
    expect_equal(s_tbl$tcr_table[[2]]$cdr3, "CASS2")
    expect_s3_class(s_tbl$tcr_table[[3]], "tbl_df")
    expect_equal(nrow(s_tbl$tcr_table[[3]]), 0L)
    expect_s3_class(s_tbl$tcr_nested, "tbl_df")
    expect_equal(colnames(s_tbl$tcr_nested), c("chain", "clonotype"))
    expect_equal(s_tbl$tcr_nested$clonotype, seq_len(n_s))
    expect_equal(s_tbl$rle_group, rep(c("A", "B"), length.out = n_s))
    expect_s3_class(s_tbl$rle_fct, "factor")
    expect_equal(levels(s_tbl$rle_fct), c("a", "b"))

    # as_tibble() preserves nested colData columns across the joined output
    tbl <- as_tibble(se)
    expect_s3_class(tbl, "tbl_df")
    expect_equal(nrow(tbl), nrow(se) * n_s)
    expect_type(tbl$tcr_cdr3, "list")
    expect_type(tbl$tcr_table, "list")
    expect_s3_class(tbl$tcr_nested, "tbl_df")
    expect_equal(colnames(tbl$tcr_nested), c("chain", "clonotype"))
    expect_s3_class(tbl$rle_fct, "factor")
})

test_that("as_tibble() and subset_feature_data() preserve nested rowData columns", {
    data(pasilla)
    se <- pasilla[1:6, 1:3]
    n_f <- nrow(se)

    rowData(se)$go_terms <- IRanges::CharacterList(lapply(seq_len(n_f), function(i) {
        c(paste0("GO:", i, "1"), paste0("GO:", i, "2"))
    }))
    rowData(se)$isoforms <- IRanges::SplitDataFrameList(lapply(seq_len(n_f), function(i) {
        if (i == 2L) {
            S4Vectors::DataFrame(tx = character(0), len = integer(0))
        } else {
            S4Vectors::DataFrame(tx = paste0("TX", i), len = i * 100L)
        }
    }))
    rowData(se)$annot <- S4Vectors::DataFrame(
        biotype = rep("protein_coding", n_f),
        rank = seq_len(n_f)
    )

    f_tbl <- subset_feature_data(se, join_GRanges = FALSE)
    expect_s3_class(f_tbl, "tbl_df")
    expect_equal(nrow(f_tbl), n_f)
    expect_type(f_tbl$go_terms, "list")
    expect_equal(f_tbl$go_terms[[1]], c("GO:11", "GO:12"))
    expect_type(f_tbl$isoforms, "list")
    expect_s3_class(f_tbl$isoforms[[1]], "tbl_df")
    expect_equal(f_tbl$isoforms[[1]]$tx, "TX1")
    expect_s3_class(f_tbl$isoforms[[2]], "tbl_df")
    expect_equal(nrow(f_tbl$isoforms[[2]]), 0L)
    expect_s3_class(f_tbl$annot, "tbl_df")
    expect_equal(colnames(f_tbl$annot), c("biotype", "rank"))

    tbl <- as_tibble(se)
    expect_s3_class(tbl, "tbl_df")
    expect_equal(nrow(tbl), n_f * ncol(se))
    expect_type(tbl$go_terms, "list")
    expect_type(tbl$isoforms, "list")
    expect_s3_class(tbl$annot, "tbl_df")
})

test_that("as_tibble() handles GRanges with duplicate names, sparse matrices, and 0-column metadata", {
    mtx <- matrix(1:12, nrow = 3, ncol = 4, dimnames = list(paste0("g", 1:3), paste0("s", 1:4)))
    se_empty <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = mtx))
    tbl_empty <- as_tibble(se_empty)
    expect_s3_class(tbl_empty, "tbl_df")
    expect_equal(nrow(tbl_empty), 12L)
    expect_equal(colnames(tbl_empty), c(".feature", ".sample", "counts"))

    # GRanges with duplicate names in colData converts cleanly to nested tibble
    se_gr <- se_empty
    gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1:4, width = 10))
    names(gr) <- rep("dup", 4)
    colData(se_gr)$region <- gr
    tbl_gr <- as_tibble(se_gr)
    expect_s3_class(tbl_gr$region, "tbl_df")
    expect_true(all(c("seqnames", "start", "end") %in% colnames(tbl_gr$region)))

    # 2D sparse Matrix inside colData converts cleanly
    se_sm <- se_empty
    colData(se_sm)$scores <- Matrix::Matrix(seq_len(8), nrow = 4, ncol = 2, sparse = TRUE)
    tbl_sm <- as_tibble(se_sm)
    expect_s3_class(tbl_sm, "tbl_df")
    expect_equal(dim(tbl_sm$scores), c(12L, 2L))
})
