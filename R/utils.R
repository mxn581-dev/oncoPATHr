# =============================================================================
# utils.R -- Internal Helper Functions
# =============================================================================


#' Summarize a MafData Object as a data.frame
#'
#' Produces a per-sample summary with mutation counts, top mutated genes,
#' and variant class breakdown.
#'
#' @param object A \code{MafData} object.
#' @return A \code{data.frame} with one row per sample.
#' @export
summarizeMaf <- function(object) {
    stopifnot(is(object, "MafData"))
    variants <- object@variants

    samples <- object@samples
    rows <- lapply(samples, function(s) {
        v <- variants[variants$Tumor_Sample_Barcode == s, , drop = FALSE]
        gene_counts <- sort(table(v$Hugo_Symbol), decreasing = TRUE)
        top_genes <- paste(head(names(gene_counts), 5), collapse = ", ")

        data.frame(
            sample        = s,
            n_variants    = nrow(v),
            n_genes       = length(unique(v$Hugo_Symbol)),
            top_genes     = top_genes,
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}


#' Run the Full oncoPATHr Pipeline
#'
#' Convenience wrapper that chains parseMaf → scoreMutations → mapPathways.
#' For prediction, call \code{predictPathway} separately with a trained model.
#'
#' @param maf MAF input (file path, data.frame, or maftools object).
#' @param pathway_map Pathway mapping for \code{\link{mapPathways}}.
#' @param scoring_method Scoring strategy. Default \code{"binary"}.
#' @param aggregation Pathway aggregation method. Default \code{"mean"}.
#' @param verbose Logical. Default TRUE.
#' @param ... Additional arguments passed to pipeline functions.
#'
#' @return A \code{PathwayScores} object.
#' @export
runPipeline <- function(maf,
                         pathway_map,
                         scoring_method = "binary",
                         aggregation = "mean",
                         verbose = TRUE,
                         ...) {

    if (verbose) message("Step 1/3: Parsing MAF...")
    maf_data <- parseMaf(maf, verbose = verbose, ...)

    if (verbose) message("Step 2/3: Scoring mutations (", scoring_method, ")...")
    scores <- scoreMutations(maf_data, method = scoring_method)

    if (verbose) message("Step 3/3: Mapping to pathways (", aggregation, ")...")
    pw_scores <- mapPathways(scores, pathway_map = pathway_map,
                             aggregation = aggregation)

    if (verbose) {
        message(sprintf(
            "Pipeline complete: %d pathways x %d samples",
            length(pw_scores@pathway_names),
            length(pw_scores@sample_ids)))
    }

    pw_scores
}
