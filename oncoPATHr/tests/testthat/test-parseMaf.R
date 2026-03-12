# ================================================================
# test-parseMaf.R — MAF Parsing and Validation Tests
# No external dependencies required.
# ================================================================

# ── Shared fixtures ──────────────────────────────────────────────

make_simple_maf <- function() {
    data.frame(
        Hugo_Symbol = c("TP53", "BRCA1", "EGFR", "PIK3CA", "KRAS",
                        "APC", "PTEN", "RB1", "MYC", "CDH1"),
        Variant_Classification = c(
            "Missense_Mutation", "Nonsense_Mutation",
            "Missense_Mutation", "Missense_Mutation", "Frame_Shift_Del",
            "Splice_Site", "Missense_Mutation", "Nonsense_Mutation",
            "Silent", "Missense_Mutation"
        ),
        Tumor_Sample_Barcode = c("S1", "S1", "S2", "S2", "S3",
                                  "S3", "S1", "S2", "S3", "S1"),
        stringsAsFactors = FALSE
    )
}


# ── Basic construction ───────────────────────────────────────────

test_that("parseMaf creates valid MafData from data.frame", {
    df <- make_simple_maf()
    maf <- parseMaf(df, verbose = FALSE)

    expect_s4_class(maf, "MafData")
    expect_true(validObject(maf))
    expect_equal(maf@source, "data.frame")
})

test_that("parseMaf filters out non-coding variants", {
    df <- make_simple_maf()
    maf <- parseMaf(df, verbose = FALSE)

    # "Silent" (MYC) should be filtered out by default
    expect_false("Silent" %in% variantClasses(maf))
    expect_equal(nVariants(maf), 9)  # 10 - 1 Silent
})

test_that("parseMaf retains correct sample count", {
    df <- make_simple_maf()
    maf <- parseMaf(df, verbose = FALSE)

    expect_equal(nSamples(maf), 3)
    expect_true(all(c("S1", "S2", "S3") %in% mafSamples(maf)))
})

test_that("parseMaf retains correct gene count after filtering", {
    df <- make_simple_maf()
    maf <- parseMaf(df, verbose = FALSE)

    # MYC was Silent and should be dropped
    expect_false("MYC" %in% mafGenes(maf))
    expect_equal(length(mafGenes(maf)), 9)
})


# ── Custom variant classes ───────────────────────────────────────

test_that("custom variant_classes filter works", {
    df <- make_simple_maf()
    maf <- parseMaf(df,
        variant_classes = c("Missense_Mutation"),
        verbose = FALSE
    )

    expect_true(all(variantClasses(maf) == "Missense_Mutation"))
    expect_lt(nVariants(maf), 10)
})

test_that("empty result from variant filter throws error", {
    df <- make_simple_maf()

    expect_error(
        parseMaf(df, variant_classes = c("Nonsense_Thing"), verbose = FALSE),
        "No variants remain after filtering"
    )
})


# ── Sample filter ────────────────────────────────────────────────

test_that("sample_filter restricts to specified samples", {
    df <- make_simple_maf()
    maf <- parseMaf(df, sample_filter = c("S1", "S2"), verbose = FALSE)

    expect_equal(nSamples(maf), 2)
    expect_false("S3" %in% mafSamples(maf))
})

test_that("invalid sample_filter throws error", {
    df <- make_simple_maf()

    expect_error(
        parseMaf(df, sample_filter = "NONEXISTENT", verbose = FALSE),
        "No variants remain after sample_filter"
    )
})


# ── Gene filter ──────────────────────────────────────────────────

test_that("gene_filter restricts to specified genes", {
    df <- make_simple_maf()
    maf <- parseMaf(df, gene_filter = c("TP53", "BRCA1"), verbose = FALSE)

    expect_true(all(mafGenes(maf) %in% c("TP53", "BRCA1")))
})


# ── min_mutations filter ─────────────────────────────────────────

test_that("min_mutations drops low-mutation samples", {
    df <- data.frame(
        Hugo_Symbol = c("TP53", "BRCA1", "EGFR"),
        Variant_Classification = rep("Missense_Mutation", 3),
        Tumor_Sample_Barcode = c("S_big", "S_big", "S_tiny")
    )
    maf <- parseMaf(df, min_mutations = 2, verbose = FALSE)

    expect_equal(nSamples(maf), 1)
    expect_equal(mafSamples(maf), "S_big")
})


# ── Input validation ─────────────────────────────────────────────

test_that("missing required columns throws informative error", {
    df <- data.frame(gene = "TP53", sample = "S1")

    expect_error(
        parseMaf(df, verbose = FALSE),
        "missing required columns"
    )
})

test_that("non-dataframe/non-path input throws error", {
    expect_error(
        parseMaf(42, verbose = FALSE),
        "must be a file path"
    )
})


# ── File reading ─────────────────────────────────────────────────

test_that("parseMaf reads example.maf from inst/extdata", {
    maf_path <- system.file("extdata", "example.maf", package = "oncoPATHr")
    skip_if(maf_path == "", message = "Example MAF not found")

    maf <- parseMaf(maf_path, verbose = FALSE)

    expect_s4_class(maf, "MafData")
    expect_gt(nVariants(maf), 0)
    expect_gt(nSamples(maf), 0)
    expect_equal(maf@source, maf_path)
})


# ── Unknown/empty gene symbols ───────────────────────────────────

test_that("Unknown and empty gene symbols are removed", {
    df <- data.frame(
        Hugo_Symbol = c("TP53", "Unknown", "", "BRCA1", NA),
        Variant_Classification = rep("Missense_Mutation", 5),
        Tumor_Sample_Barcode = rep("S1", 5)
    )
    maf <- parseMaf(df, verbose = FALSE)

    expect_false("Unknown" %in% mafGenes(maf))
    expect_false("" %in% mafGenes(maf))
    expect_equal(length(mafGenes(maf)), 2)
})


# ── Factor handling ──────────────────────────────────────────────

test_that("factor columns are handled correctly", {
    df <- data.frame(
        Hugo_Symbol = factor(c("TP53", "BRCA1", "EGFR")),
        Variant_Classification = factor(rep("Missense_Mutation", 3)),
        Tumor_Sample_Barcode = factor(c("S1", "S1", "S2"))
    )
    maf <- parseMaf(df, verbose = FALSE)

    expect_s4_class(maf, "MafData")
    expect_type(mafGenes(maf), "character")
})


# ── show method ──────────────────────────────────────────────────

test_that("MafData show method runs without error", {
    df <- make_simple_maf()
    maf <- parseMaf(df, verbose = FALSE)

    expect_output(show(maf), "MafData object")
    expect_output(show(maf), "Samples:")
    expect_output(show(maf), "Variants:")
})


# ── defaultVariantClasses ────────────────────────────────────────

test_that("defaultVariantClasses returns expected set", {
    classes <- defaultVariantClasses()

    expect_type(classes, "character")
    expect_true("Missense_Mutation" %in% classes)
    expect_true("Nonsense_Mutation" %in% classes)
    expect_true("Frame_Shift_Del" %in% classes)
    expect_true("Splice_Site" %in% classes)
    expect_false("Silent" %in% classes)
})
