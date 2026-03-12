# =============================================================================
# predictPathway.R -- VNNBio Integration for Pathway-Level Prediction
#
# This is the integration point: oncoPATHr wraps VNNBio's prediction and
# Shapley attribution. The trained VNNBio model operates on the pathway
# score matrix produced by mapPathways().
#
# VNNBio expects a [samples x genes] expression matrix. Our PathwayScores
# is [pathways x samples]. We transpose and align to the model's expected
# feature order.
# =============================================================================


#' Generate Pathway-Level Predictions via VNNBio
#'
#' Passes pathway-level disruption scores from \code{\link{mapPathways}}
#' into a trained VNNBio model to generate treatment resistance/sensitivity
#' predictions and per-pathway attributions.
#'
#' @param object A \code{PathwayScores} object.
#' @param model A trained \code{VNNBio::VNNModel} object.
#' @param compute_attributions Logical. Compute Shapley pathway attributions?
#'   Default TRUE. Requires VNNBio's \code{shapleyPathwayAttribution}.
#' @param n_perm Integer. Permutations for Shapley estimation. Default 200.
#' @param verbose Logical. Default TRUE.
#' @param ... Additional arguments passed to VNNBio prediction functions.
#'
#' @return A \code{PathwayPrediction} object.
#'
#' @details
#' ## Alignment
#'
#' The pathway score matrix must have pathways matching the VNNBio model's
#' input features (mask column names). This function handles reordering
#' and warns about missing pathways.
#'
#' ## Scoring Context
#'
#' VNNBio models are typically trained on gene expression data. When
#' using mutation-derived pathway scores as input, the model interprets
#' pathway-level disruption in the same latent space. This works because
#' both expression and mutation signals converge at the pathway level —
#' a disrupted pathway has aberrant signal regardless of whether the
#' disruption is transcriptomic or genomic.
#'
#' @export
setMethod("predictPathway", "PathwayScores",
    function(object,
             model = NULL,
             compute_attributions = TRUE,
             n_perm = 200L,
             verbose = TRUE,
             ...) {

    if (!requireNamespace("VNNBio", quietly = TRUE)) {
        stop("VNNBio package is required for pathway prediction.\n",
             "Install with: remotes::install_github('mxn581-dev/VNNBio')",
             call. = FALSE)
    }

    if (is.null(model) || !is(model, "VNNModel")) {
        stop("'model' must be a trained VNNBio::VNNModel object.",
             call. = FALSE)
    }

    pw_mat <- object@scores          # [pathways x samples]
    sample_ids <- object@sample_ids

    ## ---- align pathway features to model's expected order -------------------
    arch <- VNNBio::architecture(model)
    masks <- VNNBio::layerMasks(arch)
    model_features <- colnames(masks[[1]])  # pathway names the model expects

    if (is.null(model_features)) {
        stop("VNNBio model's architecture mask has no column names. ",
             "Cannot align pathways.", call. = FALSE)
    }

    ## Check overlap
    shared <- intersect(rownames(pw_mat), model_features)
    missing_in_scores <- setdiff(model_features, rownames(pw_mat))
    extra_in_scores <- setdiff(rownames(pw_mat), model_features)

    if (length(shared) == 0) {
        stop("No pathways overlap between PathwayScores and the VNNBio ",
             "model. Score pathways: ",
             paste(head(rownames(pw_mat), 5), collapse = ", "),
             ". Model pathways: ",
             paste(head(model_features, 5), collapse = ", "),
             call. = FALSE)
    }

    if (verbose) {
        message(sprintf("Pathway alignment: %d shared, %d missing, %d extra",
                        length(shared), length(missing_in_scores),
                        length(extra_in_scores)))
        if (length(missing_in_scores) > 0) {
            message("  Missing pathways (zero-filled): ",
                    paste(head(missing_in_scores, 5), collapse = ", "),
                    if (length(missing_in_scores) > 5) ", ..." else "")
        }
    }

    ## Build aligned matrix [model_features x samples]
    aligned_mat <- matrix(0,
        nrow = length(model_features),
        ncol = length(sample_ids),
        dimnames = list(model_features, sample_ids)
    )
    aligned_mat[shared, ] <- pw_mat[shared, , drop = FALSE]

    ## VNNBio expects [samples x genes] (here "genes" = pathways)
    X_input <- t(aligned_mat)

    ## ---- prediction --------------------------------------------------------
    preds <- tryCatch(
        as.numeric(predict(model, X_input)),
        error = function(e) {
            stop("VNNBio prediction failed: ", conditionMessage(e),
                 call. = FALSE)
        }
    )
    names(preds) <- sample_ids

    ## ---- optional Shapley attribution --------------------------------------
    attr_mat <- NULL
    if (compute_attributions) {
        if (verbose) message("Computing Shapley attributions...")
        shap <- tryCatch(
            VNNBio::shapleyPathwayAttribution(
                model, X_input,
                mode = "both",
                n_perm = as.integer(n_perm),
                verbose = verbose
            ),
            error = function(e) {
                warning("Shapley attribution failed: ",
                        conditionMessage(e),
                        "\nReturning predictions without attributions.",
                        call. = FALSE)
                NULL
            }
        )
        if (!is.null(shap) && !is.null(shap$local)) {
            attr_mat <- shap$local
        }
    }

    ## ---- assemble PathwayPrediction ----------------------------------------
    model_info <- list(
        task       = VNNBio::taskType(model),
        n_layers   = VNNBio::nLayers(arch),
        activation = VNNBio::activationFunction(arch),
        n_shared_pathways   = length(shared),
        n_missing_pathways  = length(missing_in_scores)
    )

    obj <- new("PathwayPrediction",
        predictions        = preds,
        attributions       = attr_mat,
        pathway_disruption = aligned_mat,
        pathway_names      = model_features,
        sample_ids         = sample_ids,
        task               = model_info$task,
        model_info         = model_info,
        scoring_method     = object@aggregation
    )

    validObject(obj)
    obj
})
