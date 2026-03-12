# =============================================================================
# AllGenerics.R -- S4 Generic Function Definitions
# =============================================================================


# -- MafData accessors ------------------------------------------------

#' @rdname MafData-class
#' @export
setGeneric("mafVariants", function(object) standardGeneric("mafVariants"))

#' @rdname MafData-class
#' @export
setGeneric("mafSamples", function(object) standardGeneric("mafSamples"))

#' @rdname MafData-class
#' @export
setGeneric("mafGenes", function(object) standardGeneric("mafGenes"))

#' @rdname MafData-class
#' @export
setGeneric("variantClasses", function(object)
    standardGeneric("variantClasses"))

#' @rdname MafData-class
#' @export
setGeneric("nSamples", function(object) standardGeneric("nSamples"))

#' @rdname MafData-class
#' @export
setGeneric("nVariants", function(object) standardGeneric("nVariants"))


# -- MutationScores accessors -----------------------------------------

#' @rdname MutationScores-class
#' @export
setGeneric("scoreMatrix", function(object) standardGeneric("scoreMatrix"))

#' @rdname MutationScores-class
#' @export
setGeneric("scoringMethod", function(object)
    standardGeneric("scoringMethod"))


# -- PathwayScores accessors ------------------------------------------

#' @rdname PathwayScores-class
#' @export
setGeneric("pathwayMatrix", function(object)
    standardGeneric("pathwayMatrix"))

#' @rdname PathwayScores-class
#' @export
setGeneric("pathwayNames", function(object)
    standardGeneric("pathwayNames"))

#' @rdname PathwayScores-class
#' @export
setGeneric("aggregationMethod", function(object)
    standardGeneric("aggregationMethod"))


# -- PathwayPrediction accessors --------------------------------------

#' @rdname PathwayPrediction-class
#' @export
setGeneric("predictions", function(object) standardGeneric("predictions"))

#' @rdname PathwayPrediction-class
#' @export
setGeneric("attributions", function(object) standardGeneric("attributions"))

#' @rdname PathwayPrediction-class
#' @export
setGeneric("disruptionMatrix", function(object)
    standardGeneric("disruptionMatrix"))


# -- Core pipeline generics -------------------------------------------

#' Score Mutations at the Gene Level
#'
#' @param object A \code{MafData} object.
#' @param ... Method-specific arguments.
#' @return A \code{MutationScores} object.
#' @export
setGeneric("scoreMutations", function(object, ...)
    standardGeneric("scoreMutations"))

#' Map Gene Scores to Pathway Scores
#'
#' @param object A \code{MutationScores} object.
#' @param ... Arguments including pathway mapping source.
#' @return A \code{PathwayScores} object.
#' @export
setGeneric("mapPathways", function(object, ...)
    standardGeneric("mapPathways"))

#' Generate Pathway-Level Predictions via VNNBio
#'
#' @param object A \code{PathwayScores} object.
#' @param ... Arguments including trained VNNBio model.
#' @return A \code{PathwayPrediction} object.
#' @export
setGeneric("predictPathway", function(object, ...)
    standardGeneric("predictPathway"))

#' Plot Pathway Disruption Landscape
#'
#' @param object A \code{PathwayPrediction} or \code{PathwayScores} object.
#' @param ... Additional plot arguments.
#' @return A \code{ggplot} object.
#' @export
setGeneric("plotDisruption", function(object, ...)
    standardGeneric("plotDisruption"))
