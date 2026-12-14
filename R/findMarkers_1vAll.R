#' Calculate 1 vs. All standard fold change for each gene x cell type
#'
#' For each cell type, this function computes the statistics comparing that cell
#' type (the "1") against all other cell types combined ("All"). These are the
#' t-test statistics that `scran::findMarkers(test.type = "t")` computed for two
#' groups. `DeconvoBuddies` computes them itself since `scran` deprecated
#' `findMarkers()` in Bioconductor 3.24, so the results don't change.
#'
#' Without `mod`, this is a Welch t-test of the cell type vs. all other cells,
#' and the standard log fold change uses the pooled standard deviation of both
#' groups. With `mod`, this is a t-test from a linear model with both groups
#' and the terms of `mod`, and the standard log fold change uses the residual
#' standard deviation.
#'
#' See <https://github.com/MarioniLab/scran/issues/57> for a more in depth
#' discussion about the standard log fold change statistics provided by
#' `scran::findMarkers()`.
#'
#' See also <https://youtu.be/IaclszgZb-g> for a LIBD
#' rstats club presentation on "Finding and interpreting marker genes in
#' sc/snRNA-seq data". The companion notes are available at
#' <https://docs.google.com/document/d/1BeMtKgE7gpmNywInndVC9o_ufopn-U2EZHB32bO7ObM/edit?usp=sharing>.
#'
#' @param sce A
#' [SingleCellExperiment][SingleCellExperiment::SingleCellExperiment-class]
#' object.
#' @param assay_name Name of the assay to use for calculation. See
#' see `assayNames(sce)` for possible values.
#' @param cellType_col Column name on `colData(sce)` that denotes the cell type.
#' @param add_symbol A `logical(1)` indicating whether to add the gene symbol
#' column to the marker stats table.
#' @param mod A `character(1)` string specifying a model formula with the
#' uninteresting factors to adjust for, such as `"~BrNum"` for the donor. It
#' can be `NULL` (default) if there are no uninteresting factors.
#' @param verbose A `logical(1)` choosing whether to print progress messages or
#' not.
#' @param direction A `character(1)` for the choice of direction tested for
#' gene cell type markers: `"up"` (default), `"any"`, or `"down"`. Impacts
#' p-values: if `"up"` genes with logFC < 0 will have `p.value = 1`.
#' @param BPPARAM A \linkS4class{BiocParallelParam} object specifying how to
#' parallelize computation across cell types.
#' @param raw_logFC A `logical(1)`: whether to also return non-standardized log
#' fold change values in addition to the standardized values.
#'
#' @return A `tibble::tibble()` of 1 vs. ALL standard log fold change + p-values
#' for each gene x cell type.
#' -   `gene` is the name of the gene (from `rownames(sce)`).
#' -   `logFC` the log fold change from the DE test, only returned if `raw_logFC = TRUE`.
#' -   `log.p.value` the log of the p-value of the DE test
#' -   `log.FDR` the log of the False Discovery Rate adjusted p.value
#' -   `std.logFC` the standard logFC.
#' -   `cellType.target` the cell type we're finding marker genes for
#' -   `std.logFC.rank` the rank of `std.logFC` for each cell type
#' -   `std.logFC.anno` is an annotation of the `std.logFC` value
#'    helpful for plotting.
#' @export
#'
#' @examples
#' ## load example SingleCellExperiment
#' if (!exists("sce_DLPFC_example")) sce_DLPFC_example <- fetch_deconvo_data("sce_DLPFC_example")
#' ## Explore properties of the sce object
#' sce_DLPFC_example
#'
#' ## this data contains logcounts of gene expression
#' SummarizedExperiment::assays(sce_DLPFC_example)$logcounts[1:5, 1:5]
#'
#' ## nuclei are classified in to cell types
#' table(sce_DLPFC_example$cellType_broad_hc)
#'
#' ## Get the 1vALL stats for each gene for each cell type defined in
#' ## `cellType_broad_hc`
#' marker_stats_1vAll <- findMarkers_1vAll(
#'     sce = sce_DLPFC_example,
#'     assay_name = "logcounts",
#'     cellType_col = "cellType_broad_hc",
#'     mod = "~BrNum"
#' )
#'
#' ## explore output, top markers have high logFC
#' head(marker_stats_1vAll)
#'
#' @family marker gene functions
#'
#' @importFrom purrr map
#' @importFrom dplyr mutate
#' @importFrom tibble rownames_to_column as_tibble add_column
#' @importFrom BiocParallel bplapply SerialParam
findMarkers_1vAll <- function(sce,
    assay_name = "counts",
    cellType_col = "cellType",
    add_symbol = FALSE,
    mod = NULL,
    verbose = TRUE,
    direction = "up",
    BPPARAM = BiocParallel::SerialParam(),
    raw_logFC = FALSE) {
    # RCMD Fix
    gene <- rank_marker <- cellType.target <- std.logFC <- rowData <- Symbol <- NULL

    cell_types <- unique(sce[[cellType_col]])
    names(cell_types) <- cell_types

    ## Traditional t-test with design as in PB'd/limma approach
    pd <- as.data.frame(SummarizedExperiment::colData(sce))
    # message("donor" %in% colnames(pd))

    if (verbose) cli::cli_inform(c("i" = "Running 1vALL testing for {direction}-regulated genes."))

    if (!is.null(mod)) {
        mod <- with(pd, stats::model.matrix(as.formula(mod)))
        mod <- mod[, -1, drop = FALSE] # the intercept is given by the cell type groups
    }

    markers.t.1vAll <- BiocParallel::bplapply(
        cell_types,
        function(x, sce, assay_name, mod, direction, verbose, raw_logFC) {
            if (verbose) cli::cli_inform(c("i" = "{format(Sys.time())} - Find markers for: {x}"))

            .one_vs_all_t_test(
                SummarizedExperiment::assay(sce, assay_name),
                target = sce[[cellType_col]] == x,
                design = mod,
                direction = direction,
                raw_logFC = raw_logFC
            )
        },
        BPPARAM = BPPARAM,
        sce = sce,
        assay_name = assay_name,
        mod = mod,
        direction = direction,
        verbose = verbose,
        raw_logFC = raw_logFC
    )

    if (verbose) cli::cli_inform(c("i" = "{format(Sys.time())} - Building table"))
    markers.t.1vAll.table <- do.call("rbind", markers.t.1vAll) |>
        as.data.frame() |>
        tibble::rownames_to_column("gene") |>
        mutate(gene = gsub("\\.\\d+", "", gene)) |>
        tibble::as_tibble() |>
        tibble::add_column(cellType.target = rep(cell_types, each = nrow(sce))) |>
        dplyr::group_by(cellType.target) |>
        mutate(
            std.logFC.rank = dplyr::row_number(),
            std.logFC.anno = paste0(" std logFC = ", round(std.logFC, 3))
        )

    if (add_symbol) {
        markers.t.1vAll.table$Symbol <- rowData(sce)[markers.t.1vAll.table$gene, ]$Symbol
        markers.t.1vAll.table <- markers.t.1vAll.table |>
            mutate(feature_marker = paste0(stringr::str_pad(rank_marker, 4, "left"), ": ", Symbol))
    }

    if (verbose) cli::cli_inform(c("v" = "Done!"))
    return(markers.t.1vAll.table)
}
