# =============================================================================
# AllClasses.R -- S4 Class Definitions for oncoPATHr
#
# Data flow: MAF file → MafData → MutationScores → PathwayScores → PathwayPrediction
#
# Each class is the output of one pipeline step, enabling independent testing.
# Follows VNNBio's S4 conventions for consistency.
# =============================================================================

# -- MafData ----------------------------------------------------------

#' MafData: Parsed and Validated Somatic Mutation Data
#'
#' Stores a parsed MAF file as a structured S4 object. The raw variant
#' table is retained for provenance, while key summary statistics
#' (samples, genes, variant classes) are cached for fast access.
#'
#' @slot variants A \code{data.frame} containing the parsed MAF records.
#'   At minimum columns: \code{Hugo_Symbol}, \code{Variant_Classification},
#'   \code{Tumor_Sample_Barcode}. Additional MAF columns (e.g.,
#'   \code{Chromosome}, \code{Start_Position}, \code{SIFT}, \code{PolyPhen})
#'   are preserved if present.
#' @slot samples Character vector of unique sample barcodes.
#' @slot genes Character vector of unique mutated gene symbols.
#' @slot variant_classes Character vector of variant classifications
#'   retained after filtering (e.g., \code{"Missense_Mutation"},
#'   \code{"Nonsense_Mutation"}).
#' @slot source Character scalar describing the MAF origin
#'   (e.g., file path, \code{"cBioPortal"}, \code{"maftools"}).
#'
#' @section Constructors:
#' Use \code{\link{parseMaf}} rather than calling \code{new("MafData", ...)}
#' directly.
#'
#' @name MafData-class
#' @rdname MafData-class
#' @exportClass MafData
setClass("MafData",
    slots = list(
        variants        = "data.frame",
        samples         = "character",
        genes           = "character",
        variant_classes = "character",
        source          = "character"
    ),
    prototype = list(
        variants        = data.frame(),
        samples         = character(0),
        genes           = character(0),
        variant_classes = character(0),
        source          = "unknown"
    )
)

setValidity("MafData", function(object) {
    errors <- character()

    req_cols <- c("Hugo_Symbol", "Variant_Classification",
                  "Tumor_Sample_Barcode")
    if (nrow(object@variants) > 0) {
        missing <- setdiff(req_cols, colnames(object@variants))
        if (length(missing) > 0) {
            errors <- c(errors,
                paste0("'variants' must contain columns: ",
                       paste(missing, collapse = ", ")))
        }
    }

    if (length(object@source) != 1 || is.na(object@source))
        errors <- c(errors, "'source' must be a single non-NA string")

    if (length(errors) == 0) TRUE else errors
})


# -- MutationScores ---------------------------------------------------

#' MutationScores: Gene-Level Mutation Disruption Scores
#'
#' A gene-by-sample matrix of continuous disruption scores derived from
#' discrete somatic mutation calls. Multiple scoring strategies produce
#' different matrices from the same \code{MafData} input.
#'
#' @slot scores A numeric matrix of dimensions \code{[n_genes x n_samples]}.
#'   Rownames are gene symbols; colnames are sample barcodes.
#' @slot method Character scalar describing the scoring strategy used.
#'   One of \code{"binary"}, \code{"impact"}, \code{"frequency"},
#'   \code{"custom"}.
#' @slot gene_names Character vector of gene symbols (row order).
#' @slot sample_ids Character vector of sample barcodes (column order).
#' @slot metadata Named list of method-specific parameters used during
#'   scoring (e.g., impact database version, frequency thresholds).
#'
#' @section Constructors:
#' Use \code{\link{scoreMutations}} rather than calling
#' \code{new("MutationScores", ...)} directly.
#'
#' @name MutationScores-class
#' @rdname MutationScores-class
#' @exportClass MutationScores
setClass("MutationScores",
    slots = list(
        scores      = "matrix",
        method      = "character",
        gene_names  = "character",
        sample_ids  = "character",
        metadata    = "list"
    ),
    prototype = list(
        scores      = matrix(numeric(0), nrow = 0, ncol = 0),
        method      = "binary",
        gene_names  = character(0),
        sample_ids  = character(0),
        metadata    = list()
    )
)

setValidity("MutationScores", function(object) {
    errors <- character()

    valid_methods <- c("binary", "impact", "frequency", "custom")
    if (length(object@method) != 1 || !object@method %in% valid_methods) {
        errors <- c(errors,
            paste0("'method' must be one of: ",
                   paste(valid_methods, collapse = ", ")))
    }

    if (nrow(object@scores) > 0) {
        if (nrow(object@scores) != length(object@gene_names))
            errors <- c(errors,
                "'scores' row count must equal length of 'gene_names'")
        if (ncol(object@scores) != length(object@sample_ids))
            errors <- c(errors,
                "'scores' column count must equal length of 'sample_ids'")
    }

    if (length(errors) == 0) TRUE else errors
})


# -- PathwayScores ----------------------------------------------------

#' PathwayScores: Pathway-Level Disruption Scores
#'
#' Aggregated disruption scores at the pathway level, produced by mapping
#' gene-level \code{MutationScores} onto biological pathway structures.
#' This object is the direct input to VNNBio's prediction engine.
#'
#' @slot scores A numeric matrix of dimensions
#'   \code{[n_pathways x n_samples]}. Rownames are pathway identifiers;
#'   colnames are sample barcodes.
#' @slot pathway_names Character vector of pathway identifiers.
#' @slot sample_ids Character vector of sample barcodes.
#' @slot pathway_source Character scalar (e.g., \code{"MSigDB_H"},
#'   \code{"KEGG"}).
#' @slot aggregation Character scalar describing how gene scores were
#'   aggregated per pathway. One of \code{"mean"}, \code{"max"},
#'   \code{"sum"}, \code{"presence"}.
#' @slot gene_pathway_map Reference to the mapping used (either a
#'   \code{data.frame} or \code{NULL}).
#'
#' @section Constructors:
#' Use \code{\link{mapPathways}} rather than calling
#' \code{new("PathwayScores", ...)} directly.
#'
#' @name PathwayScores-class
#' @rdname PathwayScores-class
#' @exportClass PathwayScores
setClass("PathwayScores",
    slots = list(
        scores          = "matrix",
        pathway_names   = "character",
        sample_ids      = "character",
        pathway_source  = "character",
        aggregation     = "character",
        gene_pathway_map = "ANY"
    ),
    prototype = list(
        scores          = matrix(numeric(0), nrow = 0, ncol = 0),
        pathway_names   = character(0),
        sample_ids      = character(0),
        pathway_source  = "custom",
        aggregation     = "mean",
        gene_pathway_map = NULL
    )
)

setValidity("PathwayScores", function(object) {
    errors <- character()

    valid_agg <- c("mean", "max", "sum", "presence")
    if (length(object@aggregation) != 1 ||
        !object@aggregation %in% valid_agg) {
        errors <- c(errors,
            paste0("'aggregation' must be one of: ",
                   paste(valid_agg, collapse = ", ")))
    }

    if (nrow(object@scores) > 0) {
        if (nrow(object@scores) != length(object@pathway_names))
            errors <- c(errors,
                "'scores' row count must equal length of 'pathway_names'")
        if (ncol(object@scores) != length(object@sample_ids))
            errors <- c(errors,
                "'scores' column count must equal length of 'sample_ids'")
    }

    if (length(errors) == 0) TRUE else errors
})


# -- PathwayPrediction ------------------------------------------------

#' PathwayPrediction: VNNBio Prediction Results with Clinical Context
#'
#' The terminal object in the oncoPATHr pipeline. Contains pathway-level
#' predictions, disruption attributions, and metadata linking back to
#' the input MAF and intermediate scoring steps. This is the object
#' passed to visualization and report-generation functions.
#'
#' @slot predictions Numeric vector of per-sample predictions. For
#'   classification: probabilities in [0, 1]. For regression: continuous
#'   values.
#' @slot attributions A numeric matrix of dimensions
#'   \code{[n_samples x n_pathways]} containing per-pathway attribution
#'   scores (e.g., Shapley values). \code{NULL} if attributions were not
#'   computed.
#' @slot pathway_disruption A numeric matrix of dimensions
#'   \code{[n_pathways x n_samples]} from the \code{PathwayScores} input.
#' @slot pathway_names Character vector of pathway identifiers.
#' @slot sample_ids Character vector of sample barcodes.
#' @slot task Character scalar: \code{"classification"} or
#'   \code{"regression"}.
#' @slot model_info Named list of model provenance: training dataset,
#'   architecture summary, performance metrics.
#' @slot scoring_method Character scalar from the \code{MutationScores}
#'   step.
#'
#' @section Constructors:
#' Use \code{\link{predictPathway}} rather than calling
#' \code{new("PathwayPrediction", ...)} directly.
#'
#' @name PathwayPrediction-class
#' @rdname PathwayPrediction-class
#' @exportClass PathwayPrediction
setClass("PathwayPrediction",
    slots = list(
        predictions        = "numeric",
        attributions       = "ANY",
        pathway_disruption = "matrix",
        pathway_names      = "character",
        sample_ids         = "character",
        task               = "character",
        model_info         = "list",
        scoring_method     = "character"
    ),
    prototype = list(
        predictions        = numeric(0),
        attributions       = NULL,
        pathway_disruption = matrix(numeric(0), nrow = 0, ncol = 0),
        pathway_names      = character(0),
        sample_ids         = character(0),
        task               = "classification",
        model_info         = list(),
        scoring_method     = "binary"
    )
)

setValidity("PathwayPrediction", function(object) {
    errors <- character()

    valid_tasks <- c("classification", "regression")
    if (length(object@task) != 1 || !object@task %in% valid_tasks) {
        errors <- c(errors,
            paste0("'task' must be one of: ",
                   paste(valid_tasks, collapse = ", ")))
    }

    if (length(object@predictions) > 0 &&
        length(object@predictions) != length(object@sample_ids)) {
        errors <- c(errors,
            "'predictions' length must equal length of 'sample_ids'")
    }

    if (!is.null(object@attributions) && is.matrix(object@attributions)) {
        if (nrow(object@attributions) != length(object@sample_ids))
            errors <- c(errors,
                "'attributions' row count must equal number of samples")
        if (ncol(object@attributions) != length(object@pathway_names))
            errors <- c(errors,
                "'attributions' column count must equal number of pathways")
    }

    if (length(errors) == 0) TRUE else errors
})
