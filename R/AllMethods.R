# =============================================================================
# AllMethods.R -- S4 Method Implementations
# =============================================================================

# =========================================================================== #
#                            MafData methods                                   #
# =========================================================================== #

#' @rdname MafData-class
setMethod("show", "MafData", function(object) {
    cat("MafData object\n")
    cat("  Source:    ", object@source, "\n")
    cat("  Samples:   ", length(object@samples), "\n")
    cat("  Genes:     ", length(object@genes), "\n")
    cat("  Variants:  ", nrow(object@variants), "\n")
    if (length(object@variant_classes) > 0) {
        cat("  Classes:   ",
            paste(head(object@variant_classes, 5), collapse = ", "),
            if (length(object@variant_classes) > 5) ", ..." else "", "\n")
    }
    if (length(object@samples) > 0) {
        n_show <- min(3, length(object@samples))
        cat("  Samples:   ",
            paste(head(object@samples, n_show), collapse = ", "),
            if (length(object@samples) > n_show) ", ..." else "", "\n")
    }
})

#' @rdname MafData-class
setMethod("mafVariants", "MafData", function(object) object@variants)

#' @rdname MafData-class
setMethod("mafSamples", "MafData", function(object) object@samples)

#' @rdname MafData-class
setMethod("mafGenes", "MafData", function(object) object@genes)

#' @rdname MafData-class
setMethod("variantClasses", "MafData", function(object)
    object@variant_classes)

#' @rdname MafData-class
setMethod("nSamples", "MafData", function(object) length(object@samples))

#' @rdname MafData-class
setMethod("nVariants", "MafData", function(object) nrow(object@variants))


# =========================================================================== #
#                         MutationScores methods                               #
# =========================================================================== #

#' @rdname MutationScores-class
setMethod("show", "MutationScores", function(object) {
    cat("MutationScores object\n")
    cat("  Method:   ", object@method, "\n")
    cat("  Genes:    ", length(object@gene_names), "\n")
    cat("  Samples:  ", length(object@sample_ids), "\n")
    if (nrow(object@scores) > 0) {
        score_range <- range(object@scores)
        cat("  Range:    [", round(score_range[1], 3), ", ",
            round(score_range[2], 3), "]\n", sep = "")
        nonzero_frac <- sum(object@scores != 0) / length(object@scores)
        cat("  Nonzero:  ", round(nonzero_frac * 100, 1), "%\n")
    }
})

#' @rdname MutationScores-class
setMethod("scoreMatrix", "MutationScores", function(object) object@scores)

#' @rdname MutationScores-class
setMethod("scoringMethod", "MutationScores", function(object) object@method)

#' @rdname MutationScores-class
#' @export
setMethod("dim", "MutationScores", function(x) dim(x@scores))


# =========================================================================== #
#                          PathwayScores methods                               #
# =========================================================================== #

#' @rdname PathwayScores-class
setMethod("show", "PathwayScores", function(object) {
    cat("PathwayScores object\n")
    cat("  Source:       ", object@pathway_source, "\n")
    cat("  Aggregation:  ", object@aggregation, "\n")
    cat("  Pathways:     ", length(object@pathway_names), "\n")
    cat("  Samples:      ", length(object@sample_ids), "\n")
    if (nrow(object@scores) > 0) {
        n_show <- min(5, nrow(object@scores))
        top_pw <- rownames(object@scores)[seq_len(n_show)]
        cat("  Top pathways: ",
            paste(top_pw, collapse = ", "),
            if (nrow(object@scores) > n_show) ", ..." else "", "\n")
    }
})

#' @rdname PathwayScores-class
setMethod("pathwayMatrix", "PathwayScores", function(object) object@scores)

#' @rdname PathwayScores-class
setMethod("pathwayNames", "PathwayScores", function(object)
    object@pathway_names)

#' @rdname PathwayScores-class
setMethod("aggregationMethod", "PathwayScores", function(object)
    object@aggregation)

#' @rdname PathwayScores-class
#' @export
setMethod("dim", "PathwayScores", function(x) dim(x@scores))


# =========================================================================== #
#                       PathwayPrediction methods                              #
# =========================================================================== #

#' @rdname PathwayPrediction-class
setMethod("show", "PathwayPrediction", function(object) {
    n <- length(object@predictions)
    cat("PathwayPrediction object\n")
    cat("  Task:        ", object@task, "\n")
    cat("  Samples:     ", n, "\n")
    cat("  Pathways:    ", length(object@pathway_names), "\n")
    cat("  Scoring:     ", object@scoring_method, "\n")
    if (n > 0) {
        if (object@task == "classification") {
            cat("  Pred range:  [", round(min(object@predictions), 3), ", ",
                round(max(object@predictions), 3), "]\n", sep = "")
        } else {
            cat("  Pred mean:   ", round(mean(object@predictions), 3), "\n")
        }
    }
    has_attr <- !is.null(object@attributions) &&
                is.matrix(object@attributions)
    cat("  Attributions:", if (has_attr) "available" else "not computed", "\n")
})

#' @rdname PathwayPrediction-class
setMethod("predictions", "PathwayPrediction", function(object)
    object@predictions)

#' @rdname PathwayPrediction-class
setMethod("attributions", "PathwayPrediction", function(object)
    object@attributions)

#' @rdname PathwayPrediction-class
setMethod("disruptionMatrix", "PathwayPrediction", function(object)
    object@pathway_disruption)
