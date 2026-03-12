# =============================================================================
# scoreMutations.R -- Gene-Level Mutation Scoring
#
# Converts discrete mutation calls into continuous gene-level disruption
# scores. Three strategies, all producing [genes x samples] matrices:
#
#   1. Binary: 1 if gene is mutated in sample, 0 otherwise
#   2. Impact: weighted by functional impact annotations (SIFT, PolyPhen, CADD)
#   3. Frequency: recurrent mutations scored higher (cohort-relative)
# =============================================================================


#' Score Mutations at the Gene Level
#'
#' Converts discrete mutation calls from a \code{MafData} object into a
#' continuous gene-by-sample disruption score matrix.
#'
#' @param object A \code{MafData} object from \code{\link{parseMaf}}.
#' @param method Character. Scoring strategy:
#'   \describe{
#'     \item{\code{"binary"}}{1 if any qualifying mutation, 0 otherwise.
#'       Fast, simple, interpretable. Default.}
#'     \item{\code{"impact"}}{Weighted by functional impact from MAF
#'       annotations (SIFT, PolyPhen2). Requires these columns to be present.
#'       Falls back to binary for variants without annotations.}
#'     \item{\code{"frequency"}}{Weighted by cohort-level mutation
#'       frequency. Recurrent mutations (across samples) receive higher
#'       scores. Useful for distinguishing driver from passenger mutations.}
#'   }
#' @param universe Optional character vector of ALL gene symbols to include
#'   as rows (including unmutated genes). Critical for aligning with
#'   pathway masks. If \code{NULL}, only mutated genes are included.
#' @param impact_col Character. Column name in the MAF containing functional
#'   impact scores. Only used when \code{method = "impact"}. Default
#'   \code{"SIFT"} — also checks \code{"PolyPhen"} and \code{"CADD_phred"}.
#' @param ... Additional arguments (unused).
#'
#' @return A \code{MutationScores} object.
#'
#' @details
#' ## Why a Gene-Level Matrix?
#'
#' VNNBio expects a continuous numeric matrix as input. MAF files contain
#' discrete per-variant records. This function bridges the gap by
#' aggregating variant-level data to one score per gene per sample.
#'
#' For multi-hit genes (multiple mutations in the same gene in one sample),
#' the aggregation depends on the method: binary takes max (still 1),
#' impact takes the max impact score, and frequency sums the normalized
#' frequencies.
#'
#' @export
#' @examples
#' df <- data.frame(
#'     Hugo_Symbol = c("TP53", "TP53", "BRCA1", "EGFR", "PIK3CA"),
#'     Variant_Classification = rep("Missense_Mutation", 5),
#'     Tumor_Sample_Barcode = c("S1", "S1", "S1", "S2", "S2")
#' )
#' maf_data <- parseMaf(df, verbose = FALSE)
#' scores <- scoreMutations(maf_data, method = "binary")
#' scoreMatrix(scores)
setMethod("scoreMutations", "MafData",
    function(object,
             method = c("binary", "impact", "frequency"),
             universe = NULL,
             impact_col = "SIFT",
             ...) {

    method <- match.arg(method)
    variants <- object@variants
    samples <- object@samples
    genes <- object@genes

    ## Build the universe of genes (rows of output matrix)
    if (!is.null(universe)) {
        universe <- as.character(universe)
        all_genes <- union(universe, genes)
        all_genes <- sort(all_genes)
    } else {
        all_genes <- genes
    }

    score_mat <- switch(method,
        "binary"    = .scoreBinary(variants, all_genes, samples),
        "impact"    = .scoreImpact(variants, all_genes, samples, impact_col),
        "frequency" = .scoreFrequency(variants, all_genes, samples)
    )

    meta <- list(
        n_input_variants = nrow(variants),
        n_genes_mutated  = length(genes),
        n_genes_total    = length(all_genes),
        universe_supplied = !is.null(universe)
    )
    if (method == "impact") meta$impact_col <- impact_col

    obj <- new("MutationScores",
        scores     = score_mat,
        method     = method,
        gene_names = rownames(score_mat),
        sample_ids = colnames(score_mat),
        metadata   = meta
    )

    validObject(obj)
    obj
})


# =============================================================================
# Scoring strategy: Binary
# =============================================================================

#' @keywords internal
.scoreBinary <- function(variants, genes, samples) {
    mat <- matrix(0, nrow = length(genes), ncol = length(samples),
                  dimnames = list(genes, samples))

    ## Vectorized: build index pairs from the variant table
    gene_idx <- match(variants$Hugo_Symbol, genes)
    sample_idx <- match(variants$Tumor_Sample_Barcode, samples)

    ## Drop variants for genes not in our universe
    valid <- !is.na(gene_idx) & !is.na(sample_idx)
    gene_idx <- gene_idx[valid]
    sample_idx <- sample_idx[valid]

    ## Set to 1 (idempotent for multi-hit genes)
    mat[cbind(gene_idx, sample_idx)] <- 1

    mat
}


# =============================================================================
# Scoring strategy: Functional Impact
# =============================================================================

#' @keywords internal
.scoreImpact <- function(variants, genes, samples, impact_col) {

    ## Try to find a usable impact column. Priority: user-specified,
    ## then SIFT, PolyPhen, CADD_phred
    candidate_cols <- unique(c(impact_col, "SIFT", "PolyPhen", "CADD_phred"))
    found_col <- NULL
    for (cc in candidate_cols) {
        if (cc %in% colnames(variants)) {
            found_col <- cc
            break
        }
    }

    if (is.null(found_col)) {
        message("No functional impact column found (",
                paste(candidate_cols, collapse = ", "),
                "). Falling back to binary scoring.")
        return(.scoreBinary(variants, genes, samples))
    }

    ## Extract and parse impact scores
    raw_impact <- variants[[found_col]]
    impact_scores <- .parseImpactScores(raw_impact, found_col)

    mat <- matrix(0, nrow = length(genes), ncol = length(samples),
                  dimnames = list(genes, samples))

    gene_idx <- match(variants$Hugo_Symbol, genes)
    sample_idx <- match(variants$Tumor_Sample_Barcode, samples)
    valid <- !is.na(gene_idx) & !is.na(sample_idx)

    ## For multi-hit genes: take the MAX impact score per gene-sample pair
    for (i in which(valid)) {
        gi <- gene_idx[i]
        si <- sample_idx[i]
        mat[gi, si] <- max(mat[gi, si], impact_scores[i])
    }

    mat
}


#' Parse Impact Scores from MAF Annotation Columns
#'
#' SIFT and PolyPhen columns in MAFs often contain text like
#' "deleterious(0.01)" or "probably_damaging(0.99)". This extracts
#' the numeric component and normalizes to [0, 1] where higher = more
#' damaging.
#'
#' @param raw Character or numeric vector of raw annotation values.
#' @param col_name Column name (determines parsing strategy).
#' @return Numeric vector in [0, 1].
#' @keywords internal
.parseImpactScores <- function(raw, col_name) {
    if (is.numeric(raw)) {
        scores <- raw
    } else {
        ## Extract numeric values from strings like "deleterious(0.01)"
        nums <- gsub(".*\\(([0-9.e+-]+)\\).*", "\\1", as.character(raw))
        scores <- suppressWarnings(as.numeric(nums))
    }

    ## Replace NA with 0 (unmeasured = unknown impact, treat as neutral)
    scores[is.na(scores)] <- 0

    ## SIFT: lower = more damaging (invert so higher = worse)
    ## PolyPhen: higher = more damaging (keep as-is)
    ## CADD: higher = more damaging, but scale varies (normalize)
    if (grepl("^SIFT", col_name, ignore.case = TRUE)) {
        scores <- 1 - pmin(pmax(scores, 0), 1)
    } else if (grepl("CADD", col_name, ignore.case = TRUE)) {
        ## CADD phred scores typically 0-40+; normalize by dividing by 40
        scores <- pmin(scores / 40, 1)
    } else {
        scores <- pmin(pmax(scores, 0), 1)
    }

    scores
}


# =============================================================================
# Scoring strategy: Frequency-weighted
# =============================================================================

#' @keywords internal
.scoreFrequency <- function(variants, genes, samples) {
    n_samples <- length(samples)

    ## Compute per-gene mutation frequency across the cohort
    gene_sample_pairs <- paste(variants$Hugo_Symbol,
                               variants$Tumor_Sample_Barcode, sep = "___")
    unique_pairs <- unique(gene_sample_pairs)

    ## Count how many samples each gene is mutated in
    pair_genes <- sub("___.*$", "", unique_pairs)
    gene_freq <- table(pair_genes)

    ## Normalize frequency to [0, 1]
    freq_norm <- as.numeric(gene_freq) / n_samples
    names(freq_norm) <- names(gene_freq)

    mat <- matrix(0, nrow = length(genes), ncol = length(samples),
                  dimnames = list(genes, samples))

    gene_idx <- match(variants$Hugo_Symbol, genes)
    sample_idx <- match(variants$Tumor_Sample_Barcode, samples)
    valid <- !is.na(gene_idx) & !is.na(sample_idx)

    ## Score = mutation frequency of the gene (same across samples where present)
    for (i in which(valid)) {
        gi <- gene_idx[i]
        si <- sample_idx[i]
        gene_sym <- variants$Hugo_Symbol[i]
        freq_val <- freq_norm[gene_sym]
        if (!is.na(freq_val)) {
            mat[gi, si] <- max(mat[gi, si], freq_val)
        }
    }

    mat
}
