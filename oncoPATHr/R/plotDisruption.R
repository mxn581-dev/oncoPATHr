# =============================================================================
# plotDisruption.R -- Pathway Disruption Visualization
#
# Publication-ready plots for pathway-level mutation disruption.
# =============================================================================


#' Plot Pathway Disruption Heatmap
#'
#' Visualizes the pathway-by-sample disruption matrix as a heatmap.
#' Useful for identifying patterns of pathway co-disruption across
#' a patient cohort.
#'
#' @param object A \code{PathwayScores} or \code{PathwayPrediction} object.
#' @param top_n Integer. Number of top pathways (by mean disruption)
#'   to display. Default 20.
#' @param cluster_samples Logical. Cluster sample columns? Default TRUE.
#' @param ... Additional arguments (unused).
#'
#' @return A \code{ggplot} object.
#' @export
setMethod("plotDisruption", "PathwayScores",
    function(object, top_n = 20L, cluster_samples = TRUE, ...) {

    mat <- object@scores  # [pathways x samples]

    ## Select top pathways by mean score
    pw_means <- rowMeans(mat)
    ord <- order(pw_means, decreasing = TRUE)
    n_show <- min(top_n, nrow(mat))
    top_idx <- ord[seq_len(n_show)]
    mat_sub <- mat[top_idx, , drop = FALSE]

    ## Optional sample clustering
    if (cluster_samples && ncol(mat_sub) > 2) {
        sample_ord <- tryCatch({
            hc <- hclust(dist(t(mat_sub)))
            hc$order
        }, error = function(e) seq_len(ncol(mat_sub)))
    } else {
        sample_ord <- seq_len(ncol(mat_sub))
    }
    mat_sub <- mat_sub[, sample_ord, drop = FALSE]

    ## Build long-form data.frame for ggplot
    plot_df <- expand.grid(
        pathway = rownames(mat_sub),
        sample  = colnames(mat_sub),
        stringsAsFactors = FALSE
    )
    plot_df$score <- as.vector(mat_sub)

    ## Pathway ordering: most disrupted at top
    plot_df$pathway <- factor(plot_df$pathway,
                              levels = rev(rownames(mat_sub)))
    plot_df$sample <- factor(plot_df$sample,
                             levels = colnames(mat_sub))

    ggplot(plot_df, aes(x = .data$sample, y = .data$pathway,
                        fill = .data$score)) +
        geom_tile(color = NA) +
        scale_fill_gradient2(
            low = "#f7f7f7", mid = "#fdae6b", high = "#a50f15",
            midpoint = median(mat_sub[mat_sub > 0]),
            name = "Disruption\nScore"
        ) +
        labs(
            title = "Pathway Disruption Landscape",
            subtitle = paste0(object@pathway_source, " | ",
                              object@aggregation, " aggregation"),
            x = paste0("Samples (n = ", ncol(mat_sub), ")"),
            y = NULL
        ) +
        theme_minimal(base_size = 11) +
        theme(
            axis.text.x = element_blank(),
            axis.text.y = element_text(size = 8),
            panel.grid   = element_blank()
        )
})


#' @rdname plotDisruption
#' @export
setMethod("plotDisruption", "PathwayPrediction",
    function(object, top_n = 20L, cluster_samples = TRUE, ...) {

    ## Wrap into a temporary PathwayScores for reuse
    pw_scores <- new("PathwayScores",
        scores         = object@pathway_disruption,
        pathway_names  = object@pathway_names,
        sample_ids     = object@sample_ids,
        pathway_source = "VNNBio model",
        aggregation    = object@scoring_method
    )
    plotDisruption(pw_scores, top_n = top_n,
                   cluster_samples = cluster_samples, ...)
})


# =============================================================================
# Waterfall plot: per-sample pathway disruption ranking
# =============================================================================

#' Plot Pathway Disruption Waterfall
#'
#' For a single sample, shows which pathways are most and least disrupted
#' as a horizontal bar chart. Analogous to VNNBio's Shapley local plot
#' but for the raw disruption scores.
#'
#' @param object A \code{PathwayScores} or \code{PathwayPrediction} object.
#' @param sample_idx Integer or character. Which sample to display.
#' @param top_n Integer. Number of pathways to show. Default 15.
#'
#' @return A \code{ggplot} object.
#' @export
plotWaterfall <- function(object, sample_idx = 1L, top_n = 15L) {

    if (is(object, "PathwayPrediction")) {
        mat <- object@pathway_disruption
    } else if (is(object, "PathwayScores")) {
        mat <- object@scores
    } else {
        stop("'object' must be a PathwayScores or PathwayPrediction.",
             call. = FALSE)
    }

    ## Resolve sample index
    if (is.character(sample_idx)) {
        si <- match(sample_idx, colnames(mat))
        if (is.na(si)) stop("Sample '", sample_idx, "' not found.")
        sample_idx <- si
    }

    scores <- mat[, sample_idx]
    sample_name <- colnames(mat)[sample_idx]

    ## Sort by score and take top_n
    ord <- order(abs(scores), decreasing = TRUE)
    n_show <- min(top_n, length(scores))
    show_idx <- ord[seq_len(n_show)]

    plot_df <- data.frame(
        pathway = names(scores)[show_idx],
        score   = unname(scores[show_idx]),
        stringsAsFactors = FALSE
    )
    plot_df <- plot_df[order(plot_df$score), ]
    plot_df$pathway <- factor(plot_df$pathway, levels = plot_df$pathway)

    ggplot(plot_df, aes(x = .data$pathway, y = .data$score,
                        fill = .data$score)) +
        geom_col(show.legend = FALSE) +
        coord_flip() +
        scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7",
                             high = "#b2182b",
                             midpoint = max(plot_df$score) / 2) +
        labs(
            title = paste0("Pathway Disruption: ", sample_name),
            x = NULL,
            y = "Disruption Score"
        ) +
        theme_minimal(base_size = 11) +
        theme(axis.text.y = element_text(size = 8))
}
