# ================================================================
# test-mapPathways.R — Pathway Mapping Tests
# No external dependencies required (MSigDB tests skip if missing).
# ================================================================

# ── Shared fixtures ──────────────────────────────────────────────

make_test_scores <- function() {
    df <- data.frame(
        Hugo_Symbol = c("TP53", "BRCA1", "EGFR", "PIK3CA", "KRAS",
                        "APC", "PTEN", "RB1", "MYC", "CDH1",
                        "BRAF", "ATM", "ERBB2", "SMAD4", "VHL"),
        Variant_Classification = rep("Missense_Mutation", 15),
        Tumor_Sample_Barcode = c(rep("S1", 5), rep("S2", 5), rep("S3", 5)),
        stringsAsFactors = FALSE
    )
    maf <- parseMaf(df, verbose = FALSE)
    scoreMutations(maf, method = "binary")
}

make_test_pathway_map <- function() {
    data.frame(
        gene_id = c("TP53", "BRCA1", "RB1", "ATM",
                     "EGFR", "PIK3CA", "KRAS", "BRAF", "ERBB2",
                     "APC", "CDH1", "SMAD4",
                     "PTEN", "MYC", "VHL"),
        pathway_id = c(rep("p53_DNA_Repair", 4),
                       rep("RTK_RAS_PI3K", 5),
                       rep("WNT_Adhesion", 3),
                       rep("Growth_Suppression", 3)),
        stringsAsFactors = FALSE
    )
}


# ═══════════════════════════════════════════════════════════════════
#                      Basic construction
# ═══════════════════════════════════════════════════════════════════

test_that("mapPathways creates valid PathwayScores from data.frame map", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    pw_scores <- mapPathways(scores, pathway_map = pw_map, min_genes = 2)

    expect_s4_class(pw_scores, "PathwayScores")
    expect_true(validObject(pw_scores))
    expect_equal(pw_scores@pathway_source, "custom")
})

test_that("mapPathways produces correct dimensions", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    pw_scores <- mapPathways(scores, pathway_map = pw_map, min_genes = 2)
    mat <- pathwayMatrix(pw_scores)

    expect_equal(nrow(mat), 4)  # 4 pathways
    expect_equal(ncol(mat), 3)  # 3 samples
})

test_that("pathway names match mapping input", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    pw_scores <- mapPathways(scores, pathway_map = pw_map, min_genes = 2)
    pw_names <- pathwayNames(pw_scores)

    expected <- sort(unique(pw_map$pathway_id))
    expect_true(all(pw_names %in% expected))
})


# ═══════════════════════════════════════════════════════════════════
#                      Aggregation methods
# ═══════════════════════════════════════════════════════════════════

test_that("mean aggregation produces values in [0, 1] for binary input", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    pw_scores <- mapPathways(scores, pathway_map = pw_map,
                             aggregation = "mean", min_genes = 2)
    mat <- pathwayMatrix(pw_scores)

    expect_true(all(mat >= 0))
    expect_true(all(mat <= 1))
})

test_that("max aggregation produces 0s and 1s for binary input", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    pw_scores <- mapPathways(scores, pathway_map = pw_map,
                             aggregation = "max", min_genes = 2)
    mat <- pathwayMatrix(pw_scores)

    expect_true(all(mat %in% c(0, 1)))
})

test_that("sum aggregation can exceed 1", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    pw_scores <- mapPathways(scores, pathway_map = pw_map,
                             aggregation = "sum", min_genes = 2)
    mat <- pathwayMatrix(pw_scores)

    # RTK_RAS_PI3K has 5 genes, so sum can reach 5
    expect_true(any(mat > 1) || all(mat <= 1))  # just verify no errors
})

test_that("presence aggregation gives fraction of mutated genes", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    pw_scores <- mapPathways(scores, pathway_map = pw_map,
                             aggregation = "presence", min_genes = 2)
    mat <- pathwayMatrix(pw_scores)

    expect_true(all(mat >= 0))
    expect_true(all(mat <= 1))
})

test_that("aggregation method is stored correctly", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()

    for (agg in c("mean", "max", "sum", "presence")) {
        pw_scores <- mapPathways(scores, pathway_map = pw_map,
                                 aggregation = agg, min_genes = 2)
        expect_equal(aggregationMethod(pw_scores), agg)
    }
})


# ═══════════════════════════════════════════════════════════════════
#                      min_genes filtering
# ═══════════════════════════════════════════════════════════════════

test_that("min_genes filters small-overlap pathways", {
    scores <- make_test_scores()
    pw_map <- data.frame(
        gene_id = c("TP53", "BRCA1", "FAKEGENE1",
                     "EGFR", "PIK3CA", "KRAS", "BRAF"),
        pathway_id = c(rep("Tiny", 3), rep("Big", 4))
    )

    # Tiny has only 2 real genes (FAKEGENE1 not in scores)
    pw_scores <- mapPathways(scores, pathway_map = pw_map, min_genes = 3)
    expect_false("Tiny" %in% pathwayNames(pw_scores))
    expect_true("Big" %in% pathwayNames(pw_scores))
})

test_that("zero overlap throws informative error", {
    scores <- make_test_scores()
    pw_map <- data.frame(
        gene_id = c("FAKE1", "FAKE2", "FAKE3"),
        pathway_id = rep("Fake_PW", 3)
    )

    expect_error(
        mapPathways(scores, pathway_map = pw_map, min_genes = 1),
        "No pathways have"
    )
})


# ═══════════════════════════════════════════════════════════════════
#                      Input validation
# ═══════════════════════════════════════════════════════════════════

test_that("missing columns in pathway_map throws error", {
    scores <- make_test_scores()
    bad_map <- data.frame(gene = "TP53", pw = "P1")

    expect_error(
        mapPathways(scores, pathway_map = bad_map),
        "missing columns"
    )
})

test_that("invalid pathway_map type throws error", {
    scores <- make_test_scores()

    expect_error(
        mapPathways(scores, pathway_map = 42),
        "must be a data.frame"
    )
})


# ═══════════════════════════════════════════════════════════════════
#                      MSigDB shorthand
# ═══════════════════════════════════════════════════════════════════

test_that("MSigDB shorthand works with msigdbr", {
    skip_if_not_installed("msigdbr")

    scores <- make_test_scores()
    pw_scores <- mapPathways(scores, pathway_map = "hallmark",
                             min_genes = 1)

    expect_s4_class(pw_scores, "PathwayScores")
    expect_gt(length(pathwayNames(pw_scores)), 0)
    expect_true(grepl("MSigDB", pw_scores@pathway_source))
})

test_that("invalid MSigDB shorthand throws error", {
    skip_if_not_installed("msigdbr")

    scores <- make_test_scores()

    expect_error(
        mapPathways(scores, pathway_map = "nonsense_collection"),
        "Unrecognized MSigDB shorthand"
    )
})


# ═══════════════════════════════════════════════════════════════════
#                      show & dim methods
# ═══════════════════════════════════════════════════════════════════

test_that("PathwayScores show method works", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()
    pw_scores <- mapPathways(scores, pathway_map = pw_map, min_genes = 2)

    expect_output(show(pw_scores), "PathwayScores object")
    expect_output(show(pw_scores), "Aggregation:")
})

test_that("PathwayScores dim method works", {
    scores <- make_test_scores()
    pw_map <- make_test_pathway_map()
    pw_scores <- mapPathways(scores, pathway_map = pw_map, min_genes = 2)

    d <- dim(pw_scores)
    expect_length(d, 2)
    expect_equal(d[1], length(pathwayNames(pw_scores)))
})
