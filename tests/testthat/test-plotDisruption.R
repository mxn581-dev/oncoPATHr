# ================================================================
# test-plotDisruption.R — Visualization Tests
# ================================================================

# ── Shared fixture ───────────────────────────────────────────────

make_test_pw_scores <- function() {
    df <- data.frame(
        Hugo_Symbol = c("TP53", "BRCA1", "EGFR", "PIK3CA", "KRAS",
                        "APC", "PTEN", "RB1", "MYC", "CDH1",
                        "BRAF", "ATM", "ERBB2", "SMAD4", "VHL"),
        Variant_Classification = rep("Missense_Mutation", 15),
        Tumor_Sample_Barcode = c(rep("S1", 5), rep("S2", 5), rep("S3", 5)),
        stringsAsFactors = FALSE
    )
    maf <- parseMaf(df, verbose = FALSE)
    scores <- scoreMutations(maf, method = "binary")

    pw_map <- data.frame(
        gene_id = c("TP53", "BRCA1", "RB1", "ATM",
                     "EGFR", "PIK3CA", "KRAS", "BRAF", "ERBB2",
                     "APC", "CDH1", "SMAD4",
                     "PTEN", "MYC", "VHL"),
        pathway_id = c(rep("p53_DNA_Repair", 4),
                       rep("RTK_RAS", 5),
                       rep("WNT", 3),
                       rep("Tumor_Suppressor", 3))
    )
    mapPathways(scores, pathway_map = pw_map, min_genes = 2)
}


# ═══════════════════════════════════════════════════════════════════
#                      plotDisruption
# ═══════════════════════════════════════════════════════════════════

test_that("plotDisruption returns ggplot for PathwayScores", {
    pw_scores <- make_test_pw_scores()
    p <- plotDisruption(pw_scores)

    expect_s3_class(p, "gg")
})

test_that("plotDisruption with top_n < n_pathways works", {
    pw_scores <- make_test_pw_scores()
    p <- plotDisruption(pw_scores, top_n = 2)

    expect_s3_class(p, "gg")
})

test_that("plotDisruption with cluster_samples=FALSE works", {
    pw_scores <- make_test_pw_scores()
    p <- plotDisruption(pw_scores, cluster_samples = FALSE)

    expect_s3_class(p, "gg")
})

test_that("plotDisruption on PathwayPrediction works", {
    pw_scores <- make_test_pw_scores()

    # Build a fake PathwayPrediction
    pred <- new("PathwayPrediction",
        predictions = c(0.7, 0.3, 0.5),
        pathway_disruption = pathwayMatrix(pw_scores),
        pathway_names = pathwayNames(pw_scores),
        sample_ids = pw_scores@sample_ids,
        task = "classification",
        scoring_method = "mean"
    )

    p <- plotDisruption(pred)
    expect_s3_class(p, "gg")
})


# ═══════════════════════════════════════════════════════════════════
#                      plotWaterfall
# ═══════════════════════════════════════════════════════════════════

test_that("plotWaterfall returns ggplot", {
    pw_scores <- make_test_pw_scores()
    p <- plotWaterfall(pw_scores, sample_idx = 1)

    expect_s3_class(p, "gg")
})

test_that("plotWaterfall accepts sample name", {
    pw_scores <- make_test_pw_scores()
    p <- plotWaterfall(pw_scores, sample_idx = "S2")

    expect_s3_class(p, "gg")
})

test_that("plotWaterfall with invalid sample throws error", {
    pw_scores <- make_test_pw_scores()

    expect_error(
        plotWaterfall(pw_scores, sample_idx = "NONEXISTENT"),
        "not found"
    )
})

test_that("plotWaterfall works on PathwayPrediction", {
    pw_scores <- make_test_pw_scores()
    pred <- new("PathwayPrediction",
        predictions = c(0.7, 0.3, 0.5),
        pathway_disruption = pathwayMatrix(pw_scores),
        pathway_names = pathwayNames(pw_scores),
        sample_ids = pw_scores@sample_ids,
        task = "classification",
        scoring_method = "mean"
    )

    p <- plotWaterfall(pred, sample_idx = 1)
    expect_s3_class(p, "gg")
})
