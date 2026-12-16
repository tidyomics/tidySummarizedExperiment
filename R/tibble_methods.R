#' @name as_tibble
#' @rdname as_tibble
#' @inherit tibble::as_tibble
#' @return `tibble`
#' 
#' @examples
#' tidySummarizedExperiment::pasilla %>%
#'     as_tibble()
#'     
#' tidySummarizedExperiment::pasilla %>%
#'     as_tibble(.subset=-c(condition, type))
#' 
#' @importFrom purrr reduce
#' @importFrom purrr map
#' @importFrom tidyr spread
#' @importFrom stats setNames
#' @importFrom tibble enframe
#' @importFrom SummarizedExperiment colData
#' @importFrom pkgconfig get_config
#' @references
#' Hutchison, W.J., Keyes, T.J., The tidyomics Consortium. et al. The tidyomics ecosystem: enhancing omic data analyses. Nat Methods 21, 1166–1170 (2024). https://doi.org/10.1038/s41592-024-02299-2
#' 
#' Müller, K., Wickham, H. (2023). tibble: Simple Data Frames. R package version 3.2.1, https://CRAN.R-project.org/package=tibble
#' @export
as_tibble.SummarizedExperiment <- function(x, ...,
    .name_repair=c("check_unique", "unique", "universal", "minimal"),
    rownames=pkgconfig::get_config("tibble::rownames", NULL)) {

    .as_tibble_optimised(x = x, ...,
        .name_repair=.name_repair, rownames=rownames)

}

.as_tibble_optimised <- function(x, skip_GRanges=FALSE, .subset=NULL,
    .name_repair=c("check_unique", "unique", "universal", "minimal"),
    rownames=pkgconfig::get_config("tibble::rownames", NULL)) {
  
    .subset <- enquo(.subset)

    # Ensure SummarizedExperiment dimnames are consistent before any conversion.
    # This is important because colData()/rowData() conversion can implicitly
    # repair duplicated rownames using base::make.unique() (with '.'), which can
    # desynchronize them from assay/sample identifiers.
    x <- check_se_dimnames(x)
  
    sample_info <-
        colData(x) %>%
    
        # If reserved column names are present add .x
        change_reserved_column_names(x) %>% 

        # Convert to tibble directly without routing nested columns through as.data.frame()
        convert_dataframe_to_tibble(id_col = s_(x)$name, .name_repair = .name_repair) %>% 
        setNames(c(s_(x)$name, colnames(colData(x))))
  
    range_list <- if (skip_GRanges) {
        list(tibble())
    } else {
        get_special_datasets(x)
    }

    range_info <- reduce(range_list, left_join, by = "coordinate")
    
    gene_info <-
        rowData(x) %>% 
    
        # If reserved column names are present add .x
        change_reserved_column_names(x)%>% 
  
        # Convert to tibble directly without routing nested columns through as.data.frame()
        convert_dataframe_to_tibble(id_col = f_(x)$name, .name_repair = .name_repair) %>% 
        setNames(c(f_(x)$name, colnames(rowData(x))))
  
    count_info <- get_count_datasets(x)
  
    # Return 
    if (quo_is_null(.subset))
    
        # If I want to return all columns
        {
            out <- count_info %>%
                full_join(sample_info, by = s_(x)$name) %>%
                full_join(gene_info, by = f_(x)$name)
            
            if (nrow(range_info) > 0) {
                out <- out %>% left_join(range_info) %>% suppressMessages()
            }
            
            out
        }
    
    # This function outputs a tibble after subsetting the columns
    else subset_tibble_output(x, count_info, sample_info,
        gene_info, range_info, !!.subset)
}

#' Convert a single DataFrame column to a tibble-compatible vector or list
#'
#' Avoids `S4Vectors::as.data.frame()`, which is slow on `CompressedList`
#' columns (e.g., TCR `SplitDataFrameList`) and flattens nested `DataFrame`s.
#'
#' @keywords internal
#'
#' @importFrom methods is
#' @importFrom vctrs vec_chop
#' @importFrom S4Vectors elementNROWS
#' @importFrom stats setNames
#' @importFrom tibble as_tibble
#'
#' @param column A single column extracted from a `colData` or `rowData` `DFrame`.
#' @param .name_repair Name repair strategy passed to `as_tibble()`.
#'
#' @return A base vector, matrix, list, or `tibble` suitable as a tibble column.
#'
#' @noRd
convert_dataframe_column_to_tibble_column <- function(column, .name_repair = "check_unique") {
    # Base R vectors, factors, lists, matrices, and data.frames pass through
    if (!isS4(column)) return(column)

    # Preserve nested DataFrames as nested tibbles rather than flattening them
    if (is(column, "DataFrame")) {
        return(convert_dataframe_to_tibble(column, .name_repair = .name_repair))
    }

    # CompressedList (SplitDataFrameList, CharacterList, GRangesList, ...):
    # convert the flat unlisted data once, then split by element length to
    # avoid allocating one S4 object per row via as.list().
    if (is(column, "CompressedList")) {
        flat <- convert_dataframe_column_to_tibble_column(
            unlist(column, use.names = FALSE),
            .name_repair = .name_repair
        )
        out <- vec_chop(flat, sizes = elementNROWS(column))
        return(setNames(out, names(column)))
    }

    # Uncompressed Bioconductor List (e.g. SimpleList)
    if (is(column, "SimpleList")) return(as.list(column))

    # 2D S4 matrices (e.g. sparse Matrix), which as.data.frame() rejects
    if (length(dim(column)) == 2L) return(as.matrix(column))

    # Other S4 vectors (e.g. Rle, DNAStringSet, GRanges, IRanges):
    # drop row names to avoid duplicate-name errors (e.g. named GRanges),
    # unwrap 1-column data frames to vectors, and keep multi-column ones as tibbles.
    df <- as.data.frame(column, row.names = NULL)
    if (ncol(df) == 1L) df[[1L]] else as_tibble(df, .name_repair = .name_repair)
}

#' Convert a Bioconductor DataFrame directly to a tibble
#'
#' Converts each `colData` or `rowData` column without routing through
#' `S4Vectors::as.data.frame()` and optionally prepends row names as `id_col`.
#'
#' @keywords internal
#'
#' @importFrom stats setNames
#' @importFrom tibble as_tibble new_tibble
#'
#' @param dataframe A Bioconductor `DFrame`/`DataFrame` (e.g. `colData(x)` or `rowData(x)`).
#' @param id_col Optional column name for row names (`rownames(dataframe)`).
#' @param .name_repair Name repair strategy passed to `as_tibble()`.
#'
#' @return A `tibble`.
#'
#' @noRd
convert_dataframe_to_tibble <- function(dataframe, id_col = NULL, .name_repair = "check_unique") {
    cols <- lapply(
        as.list(dataframe),
        convert_dataframe_column_to_tibble_column,
        .name_repair = .name_repair
    )

    # Prepend row names unless dataframe already has a column with that name
    if (!is.null(id_col) && !(id_col %in% names(cols))) {
        rn <- rownames(dataframe)
        if (is.null(rn)) rn <- as.character(seq_len(nrow(dataframe)))
        cols <- c(setNames(list(rn), id_col), cols)
    }

    # Preserve row count when dataframe has 0 columns (e.g. an empty nested DataFrame)
    if (length(cols) == 0L) return(new_tibble(list(), nrow = nrow(dataframe)))
    as_tibble(cols, .name_repair = .name_repair)
}
