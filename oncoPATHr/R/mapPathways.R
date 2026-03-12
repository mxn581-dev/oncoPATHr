# =============================================================================
# mapPathways.R -- Gene-to-Pathway Mapping
#
# Maps gene-level MutationScores onto pathway structures. This is the
# bridge between oncoPATHr's mutation processing and VNNBio's pathway-
# constrained architecture.
#
# Supports two input modes:
#   1. A data.frame with gene_id / pathway_id columns (lightweight, no deps)
#   2. A VNNBio GenePathwayMap object (reuses VNNBio's masking infrastructure)
# =============================================================================


#' Map Gene-Level Mutation Scores to Pathways
#'
#' Aggregates gene-level disruption scores into pathway-level scores
#' using a gene-to-pathway mapping. The output is a \code{PathwayScores}
#' object ready for VNNBio prediction.
#'
#' @param object A \code{MutationScores} object.
#' @param pathway_map One of:
#'   \itemize{
#'     \item A \code{data.frame} with columns \code{gene_id} and
#'       \code{pathway_id} (and optionally \code{weight}).
#'     \item A VNNBio \code{GenePathwayMap} object (if VNNBio is installed).
#'     \item A character string: one of \code{"hallmark"}, \code{"kegg"},
#'       \code{"gobp"} to auto-fetch from MSigDB via msigdbr.
#'   }
#' @param aggregation Character. How to aggregate gene scores within each
#'   pathway:
#'   \describe{
#'     \item{\code{"mean"}}{Mean of gene scores in the pathway. Robust
#'       to pathway size differences. Default.}
#'     \item{\code{"max"}}{Maximum gene score. Captures the most disrupted
#'       gene per pathway.}
#'     \item{\code{"sum"}}{Sum of gene scores. Sensitive to pathway size
#'       (larger pathways score higher). Use with caution.}
#'     \item{\code{"presence"}}{Fraction of pathway genes that are
#'       mutated (score > 0). A pathway-level mutation rate.}
#'   }
#' @param min_genes Integer. Minimum genes overlapping between the score
#'   matrix and the pathway for the pathway to be included. Default 3.
#' @param ... Additional arguments (unused).
#'
#' @return A \code{PathwayScores} object.
#'
#' @export
#' @examples
#' # Build a simple pathway mapping
#' df <- data.frame(
#'     Hugo_Symbol = c("TP53", "BRCA1", "EGFR", "PIK3CA", "KRAS",
#'                     "APC", "PTEN", "RB1", "MYC", "CDH1"),
#'     Variant_Classification = rep("Missense_Mutation", 10),
#'     Tumor_Sample_Barcode = rep(c("S1", "S2"), each = 5)
#' )
#' maf_data <- parseMaf(df, verbose = FALSE)
#' scores <- scoreMutations(maf_data, method = "binary")
#'
#' pw_map <- data.frame(
#'     gene_id = c("TP53", "BRCA1", "RB1", "EGFR", "PIK3CA", "KRAS",
#'                 "APC", "PTEN", "CDH1", "MYC"),
#'     pathway_id = c(rep("p53_Signaling", 3), rep("RTK_RAS", 3),
#'                    rep("WNT", 2), rep("Adhesion", 2))
#' )
#' pw_scores <- mapPathways(scores, pathway_map = pw_map)
#' pathwayMatrix(pw_scores)
setMethod("mapPathways", "MutationScores",
    function(object,
             pathway_map,
             aggregation = c("mean", "max", "sum", "presence"),
             min_genes = 3L,
             ...) {

    aggregation <- match.arg(aggregation)
    score_mat <- object@scores
    gene_names <- object@gene_names
    sample_ids <- object@sample_ids

    ## ---- resolve pathway_map to a gene-pathway data.frame -------------------
    resolved <- .resolvePathwayMap(pathway_map, gene_names)
    mapping <- resolved$mapping
    source_label <- resolved$source

    ## ---- build pathway gene lists ------------------------------------------
    pw_genes <- split(mapping$gene_id, mapping$pathway_id)

    ## Filter pathways with insufficient overlap
    overlap_counts <- vapply(pw_genes, function(g) {
        sum(g %in% gene_names)
    }, integer(1))

    keep_pw <- names(overlap_counts)[overlap_counts >= min_genes]
    if (length(keep_pw) == 0) {
        stop("No pathways have >= ", min_genes, " genes overlapping with ",
             "the score matrix (", length(gene_names), " genes). ",
             "Check that gene ID types match.", call. = FALSE)
    }

    n_dropped <- length(pw_genes) - length(keep_pw)
    if (n_dropped > 0) {
        message("Dropped ", n_dropped, " pathway(s) with < ", min_genes,
                " overlapping genes.")
    }
    pw_genes <- pw_genes[keep_pw]

    ## ---- aggregate gene scores per pathway ---------------------------------
    pw_mat <- matrix(0, nrow = length(pw_genes), ncol = length(sample_ids),
                     dimnames = list(names(pw_genes), sample_ids))

    agg_fn <- switch(aggregation,
        "mean"     = function(x) mean(x, na.rm = TRUE),
        "max"      = function(x) max(x, na.rm = TRUE),
        "sum"      = function(x) sum(x, na.rm = TRUE),
        "presence" = function(x) mean(x > 0, na.rm = TRUE)
    )

    for (pw_name in names(pw_genes)) {
        ## Intersect pathway genes with available scored genes
        pw_g <- intersect(pw_genes[[pw_name]], gene_names)
        if (length(pw_g) == 0) next

        ## Extract the sub-matrix for this pathway's genes
        sub_mat <- score_mat[pw_g, , drop = FALSE]

        ## Aggregate across genes for each sample
        pw_mat[pw_name, ] <- apply(sub_mat, 2, agg_fn)
    }

    ## ---- build PathwayScores object ----------------------------------------
    obj <- new("PathwayScores",
        scores          = pw_mat,
        pathway_names   = rownames(pw_mat),
        sample_ids      = colnames(pw_mat),
        pathway_source  = source_label,
        aggregation     = aggregation,
        gene_pathway_map = mapping
    )

    validObject(obj)
    obj
})


# =============================================================================
# Internal: resolve pathway map from various input types
# =============================================================================

#' Resolve Pathway Map Input to a Standard data.frame
#'
#' Handles three input types: data.frame, VNNBio GenePathwayMap, or
#' a shorthand string for MSigDB collections.
#'
#' @param pathway_map The user-provided pathway map input.
#' @param gene_names Character vector of gene names in the score matrix.
#' @return List with \code{mapping} (data.frame) and \code{source} (string).
#' @keywords internal
.resolvePathwayMap <- function(pathway_map, gene_names) {

    ## Case 1: data.frame
    if (is.data.frame(pathway_map)) {
        required <- c("gene_id", "pathway_id")
        missing_cols <- setdiff(required, colnames(pathway_map))
        if (length(missing_cols) > 0) {
            stop("pathway_map data.frame missing columns: ",
                 paste(missing_cols, collapse = ", "), call. = FALSE)
        }
        return(list(
            mapping = pathway_map,
            source  = "custom"
        ))
    }

    ## Case 2: VNNBio GenePathwayMap
    if (is(pathway_map, "GenePathwayMap")) {
        ## Extract mapping table from VNNBio object using accessor
        ## to avoid direct slot access
        mapping <- tryCatch(
            VNNBio::mappingTable(pathway_map),
            error = function(e) pathway_map@mapping
        )
        src <- tryCatch(
            VNNBio::maskSource(pathway_map),
            error = function(e) pathway_map@source
        )
        return(list(mapping = mapping, source = src))
    }

    ## Case 3: MSigDB shorthand string
    if (is.character(pathway_map) && length(pathway_map) == 1) {
        return(.fetchMSigDB(pathway_map, gene_names))
    }

    stop("'pathway_map' must be a data.frame, VNNBio GenePathwayMap, ",
         "or one of 'hallmark', 'kegg', 'gobp'.", call. = FALSE)
}


#' Fetch Pathway Mapping from MSigDB
#'
#' @param shorthand One of "hallmark", "kegg", "gobp".
#' @param gene_names Gene symbols for context.
#' @return List with mapping and source.
#' @keywords internal
.fetchMSigDB <- function(shorthand, gene_names) {

    if (!requireNamespace("msigdbr", quietly = TRUE)) {
        stop("msigdbr package required for MSigDB pathway maps.\n",
             "Install with: BiocManager::install('msigdbr')",
             call. = FALSE)
    }

    params <- switch(tolower(shorthand),
        "hallmark" = list(cat = "H", subcat = NULL, label = "MSigDB_H"),
        "kegg"     = list(cat = "C2", subcat = "CP:KEGG",
                         label = "MSigDB_KEGG"),
        "gobp"     = list(cat = "C5", subcat = "GO:BP",
                         label = "MSigDB_GO:BP"),
        stop("Unrecognized MSigDB shorthand '", shorthand, "'. ",
             "Use 'hallmark', 'kegg', or 'gobp'.", call. = FALSE)
    )

    ## Handle msigdbr API version differences (collection vs category)
    if ("collection" %in% names(formals(msigdbr::msigdbr))) {
        msig_args <- list(species = "Homo sapiens", collection = params$cat)
        if (!is.null(params$subcat)) msig_args$subcollection <- params$subcat
    } else {
        msig_args <- list(species = "Homo sapiens", category = params$cat)
        if (!is.null(params$subcat)) msig_args$subcategory <- params$subcat
    }
    msig_df <- do.call(msigdbr::msigdbr, msig_args)

    mapping <- data.frame(
        gene_id    = as.character(msig_df$gene_symbol),
        pathway_id = as.character(msig_df$gs_name),
        stringsAsFactors = FALSE
    )

    list(mapping = unique(mapping), source = params$label)
}
