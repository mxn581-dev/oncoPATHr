# ================================================================
# test-scoreMutations.R — Gene-Level Scoring Tests
# No external dependencies required.
# ================================================================

# ── Shared fixtures ──────────────────────────────────────────────

make_scored_maf <- function() {
    df <- data.frame(
        Hugo_Symbol = c("TP53", "TP53", "BRCA1", "EGFR", "PIK3CA",
                        "PIK3CA", "KRAS", "APC", "PTEN"),
        Variant_Classification = rep("Missense_Mutation", 9),
        Tumor_Sample_Barcode = c("S1", "S1", "S1", "S2", "S2",
                                  "S3", "S3", "S3", "S1"),
        SIFT = c("deleterious(0.01)", "deleterious(0.05)",
                 "deleterious(0.03)", "tolerated(0.45)",
                 "deleterious(0.02)", "deleterious(0.02)",
                 "deleterious(0.0)", ".", "."),
        stringsAsFactors = FALSE
    )
    parseMaf(df, verbose = FALSE)
}


# ═══════════════════════════════════════════════════════════════════
#                      Binary Scoring
# ═══════════════════════════════════════════════════════════════════

test_that("binary scoring returns correct dimensions", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "binary")

    expect_s4_class(scores, "MutationScores")
    expect_equal(scoringMethod(scores), "binary")

    mat <- scoreMatrix(scores)
    expect_equal(nrow(mat), length(mafGenes(maf)))
    expect_equal(ncol(mat), nSamples(maf))
})

test_that("binary scoring produces only 0s and 1s", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "binary")
    mat <- scoreMatrix(scores)

    expect_true(all(mat %in% c(0, 1)))
})

test_that("binary scoring: multi-hit gene still scores 1", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "binary")
    mat <- scoreMatrix(scores)

    # TP53 has 2 mutations in S1 but should still be 1
    expect_equal(mat["TP53", "S1"], 1)
})

test_that("binary scoring: unmutated gene-sample pairs are 0", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "binary")
    mat <- scoreMatrix(scores)

    # EGFR is only mutated in S2
    expect_equal(mat["EGFR", "S1"], 0)
    expect_equal(mat["EGFR", "S2"], 1)
    expect_equal(mat["EGFR", "S3"], 0)
})


# ═══════════════════════════════════════════════════════════════════
#                      Universe alignment
# ═══════════════════════════════════════════════════════════════════

test_that("universe parameter adds unmutated genes as zero rows", {
    maf <- make_scored_maf()
    universe <- c(mafGenes(maf), "FAKEGENE1", "FAKEGENE2")

    scores <- scoreMutations(maf, method = "binary", universe = universe)
    mat <- scoreMatrix(scores)

    expect_true("FAKEGENE1" %in% rownames(mat))
    expect_true("FAKEGENE2" %in% rownames(mat))
    expect_equal(sum(mat["FAKEGENE1", ]), 0)
    expect_equal(sum(mat["FAKEGENE2", ]), 0)
})

test_that("universe preserves all requested genes", {
    maf <- make_scored_maf()
    universe <- paste0("Gene_", 1:100)

    scores <- scoreMutations(maf, method = "binary", universe = universe)
    mat <- scoreMatrix(scores)

    # Should have all universe genes + any mutated genes not in universe
    expect_gte(nrow(mat), 100)
})


# ═══════════════════════════════════════════════════════════════════
#                      Impact Scoring
# ═══════════════════════════════════════════════════════════════════

test_that("impact scoring produces values in [0, 1]", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "impact")
    mat <- scoreMatrix(scores)

    expect_true(all(mat >= 0))
    expect_true(all(mat <= 1))
})

test_that("impact scoring: SIFT inversion (lower raw = higher score)", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "impact")
    mat <- scoreMatrix(scores)

    # KRAS has SIFT 0.0 (deleterious) → should score near 1.0
    # EGFR has SIFT 0.45 (tolerated) → should score near 0.55
    expect_gt(mat["KRAS", "S3"], mat["EGFR", "S2"])
})

test_that("impact scoring falls back to binary without annotation columns", {
    df <- data.frame(
        Hugo_Symbol = c("TP53", "BRCA1"),
        Variant_Classification = rep("Missense_Mutation", 2),
        Tumor_Sample_Barcode = c("S1", "S1")
    )
    maf <- parseMaf(df, verbose = FALSE)

    expect_message(
        scores <- scoreMutations(maf, method = "impact"),
        "Falling back to binary"
    )
    mat <- scoreMatrix(scores)
    expect_true(all(mat %in% c(0, 1)))
})


# ═══════════════════════════════════════════════════════════════════
#                      Frequency Scoring
# ═══════════════════════════════════════════════════════════════════

test_that("frequency scoring produces values in [0, 1]", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "frequency")
    mat <- scoreMatrix(scores)

    expect_true(all(mat >= 0))
    expect_true(all(mat <= 1))
})

test_that("frequency scoring: recurrent gene scores higher", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "frequency")
    mat <- scoreMatrix(scores)

    # PIK3CA is mutated in S2 and S3 (2/3 samples)
    # EGFR is mutated only in S2 (1/3 samples)
    expect_gt(mat["PIK3CA", "S2"], mat["EGFR", "S2"])
})


# ═══════════════════════════════════════════════════════════════════
#                      Edge cases & validation
# ═══════════════════════════════════════════════════════════════════

test_that("MutationScores show method runs without error", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "binary")

    expect_output(show(scores), "MutationScores object")
    expect_output(show(scores), "binary")
})

test_that("dim method works on MutationScores", {
    maf <- make_scored_maf()
    scores <- scoreMutations(maf, method = "binary")

    d <- dim(scores)
    expect_length(d, 2)
    expect_equal(d[1], length(mafGenes(maf)))
    expect_equal(d[2], nSamples(maf))
})

test_that("single-sample MAF produces valid scores", {
    df <- data.frame(
        Hugo_Symbol = c("TP53", "BRCA1"),
        Variant_Classification = rep("Missense_Mutation", 2),
        Tumor_Sample_Barcode = rep("S_only", 2)
    )
    maf <- parseMaf(df, verbose = FALSE)
    scores <- scoreMutations(maf, method = "binary")

    expect_equal(ncol(scoreMatrix(scores)), 1)
})

test_that("single-gene MAF produces valid scores", {
    df <- data.frame(
        Hugo_Symbol = rep("TP53", 3),
        Variant_Classification = rep("Missense_Mutation", 3),
        Tumor_Sample_Barcode = c("S1", "S2", "S3")
    )
    maf <- parseMaf(df, verbose = FALSE)
    scores <- scoreMutations(maf, method = "binary")

    expect_equal(nrow(scoreMatrix(scores)), 1)
    expect_true(all(scoreMatrix(scores) == 1))
})
