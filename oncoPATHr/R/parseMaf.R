# =============================================================================
# parseMaf.R -- MAF File Parsing and Validation
#
# Entry point for the oncoPATHr pipeline. Reads standard MAF files from
# any major source (GDC/TCGA, cBioPortal, AACR GENIE, Mutect2, etc.),
# validates required columns, filters by variant classification, and
# returns a structured MafData object.
#
# Design decision: we implement our own lean parser using data.table::fread
# rather than depending on maftools at the Imports level. Rationale:
# (1) keeps the dependency footprint minimal — maftools pulls in many
#     Bioconductor pkgs; (2) MAF files are tab-delimited with a well-defined
#     spec, so parsing is straightforward; (3) maftools objects can be
#     converted via fromMaftools() for users who already have them.
# =============================================================================


#' Default Nonsynonymous Variant Classifications
#'
#' The standard set of variant classifications considered functionally
#' impactful for mutation scoring. Matches the GDC MAF specification
#' and maftools defaults.
#'
#' @return Character vector of variant classification strings.
#' @export
defaultVariantClasses <- function() {
    c("Missense_Mutation",
      "Nonsense_Mutation",
      "Frame_Shift_Del",
      "Frame_Shift_Ins",
      "In_Frame_Del",
      "In_Frame_Ins",
      "Splice_Site",
      "Translation_Start_Site",
      "Nonstop_Mutation")
}


#' Parse a MAF File into a MafData Object
#'
#' Reads a standard Mutation Annotation Format file, validates the
#' required columns, filters variants by classification, and returns
#' a structured \code{MafData} S4 object.
#'
#' @param maf One of:
#'   \itemize{
#'     \item A file path (character) to a \code{.maf} or \code{.maf.gz} file.
#'     \item A \code{data.frame} already in memory (e.g., from
#'       \code{data.table::fread} or another source).
#'     \item A \code{MAF} object from the \code{maftools} package (detected
#'       via class check).
#'   }
#' @param variant_classes Character vector of \code{Variant_Classification}
#'   values to retain. Default: \code{\link{defaultVariantClasses}()} which
#'   keeps nonsynonymous protein-coding mutations.
#' @param sample_filter Optional character vector of sample barcodes to
#'   retain. If \code{NULL} (default), all samples are kept.
#' @param gene_filter Optional character vector of gene symbols to retain.
#'   Useful for restricting to a specific gene panel.
#' @param min_mutations Integer. Minimum number of mutations a sample must
#'   have (after filtering) to be retained. Default 1.
#' @param verbose Logical. Print parsing summary? Default TRUE.
#'
#' @return A validated \code{MafData} object.
#'
#' @details
#' ## MAF Format Notes
#'
#' The Mutation Annotation Format is the standard output of somatic
#' variant calling pipelines. Required columns for oncoPATHr are:
#' \code{Hugo_Symbol}, \code{Variant_Classification}, and
#' \code{Tumor_Sample_Barcode}. Additional columns (e.g.,
#' \code{Chromosome}, \code{Start_Position}, \code{SIFT},
#' \code{PolyPhen}, \code{t_alt_count}) are preserved if present
#' and may be used by downstream scoring functions.
#'
#' MAF files may contain comment lines starting with \code{#} and a
#' header row beginning with \code{Hugo_Symbol}. Both are handled
#' automatically.
#'
#' @export
#' @examples
#' # From a data.frame:
#' df <- data.frame(
#'     Hugo_Symbol = c("TP53", "BRCA1", "EGFR", "PIK3CA", "KRAS"),
#'     Variant_Classification = c("Missense_Mutation", "Nonsense_Mutation",
#'         "Missense_Mutation", "Missense_Mutation", "Frame_Shift_Del"),
#'     Tumor_Sample_Barcode = c("S1", "S1", "S2", "S2", "S3")
#' )
#' maf_data <- parseMaf(df)
#' maf_data
parseMaf <- function(maf,
                     variant_classes = defaultVariantClasses(),
                     sample_filter = NULL,
                     gene_filter = NULL,
                     min_mutations = 1L,
                     verbose = TRUE) {

    source_label <- "data.frame"

    ## ---- dispatch on input type --------------------------------------------
    if (is.character(maf) && length(maf) == 1) {
        ## File path
        source_label <- maf
        maf <- .readMafFile(maf)

    } else if (.isMaftoolsObject(maf)) {
        ## maftools MAF object
        source_label <- "maftools"
        maf <- .fromMaftools(maf)

    } else if (!is.data.frame(maf)) {
        stop("'maf' must be a file path, data.frame, or maftools MAF object.",
             call. = FALSE)
    }

    ## ---- validate required columns -----------------------------------------
    required <- c("Hugo_Symbol", "Variant_Classification",
                  "Tumor_Sample_Barcode")
    missing_cols <- setdiff(required, colnames(maf))
    if (length(missing_cols) > 0) {
        stop("MAF data missing required columns: ",
             paste(missing_cols, collapse = ", "),
             "\nFound columns: ",
             paste(head(colnames(maf), 10), collapse = ", "),
             if (ncol(maf) > 10) ", ..." else "",
             call. = FALSE)
    }

    ## Coerce key columns to character to avoid factor-level issues
    maf$Hugo_Symbol <- as.character(maf$Hugo_Symbol)
    maf$Variant_Classification <- as.character(maf$Variant_Classification)
    maf$Tumor_Sample_Barcode <- as.character(maf$Tumor_Sample_Barcode)

    ## ---- filter by variant classification ----------------------------------
    n_before <- nrow(maf)
    maf <- maf[maf$Variant_Classification %in% variant_classes, , drop = FALSE]

    if (nrow(maf) == 0) {
        stop("No variants remain after filtering by variant_classes. ",
             "Input had ", n_before, " variants. Check that your MAF uses ",
             "standard Variant_Classification values.",
             call. = FALSE)
    }

    ## ---- optional sample filter --------------------------------------------
    if (!is.null(sample_filter)) {
        sample_filter <- as.character(sample_filter)
        maf <- maf[maf$Tumor_Sample_Barcode %in% sample_filter, , drop = FALSE]
        if (nrow(maf) == 0) {
            stop("No variants remain after sample_filter. ",
                 "Check that barcodes match.", call. = FALSE)
        }
    }

    ## ---- optional gene filter ----------------------------------------------
    if (!is.null(gene_filter)) {
        gene_filter <- as.character(gene_filter)
        maf <- maf[maf$Hugo_Symbol %in% gene_filter, , drop = FALSE]
        if (nrow(maf) == 0) {
            stop("No variants remain after gene_filter.", call. = FALSE)
        }
    }

    ## ---- remove "Unknown" / empty gene symbols -----------------------------
    maf <- maf[!is.na(maf$Hugo_Symbol) &
               maf$Hugo_Symbol != "" &
               maf$Hugo_Symbol != "Unknown", , drop = FALSE]

    ## ---- min_mutations per sample ------------------------------------------
    sample_counts <- table(maf$Tumor_Sample_Barcode)
    keep_samples <- names(sample_counts)[sample_counts >= min_mutations]
    maf <- maf[maf$Tumor_Sample_Barcode %in% keep_samples, , drop = FALSE]

    if (nrow(maf) == 0) {
        stop("No variants remain after min_mutations filter (min=",
             min_mutations, ").", call. = FALSE)
    }

    ## ---- build MafData object ----------------------------------------------
    samples <- sort(unique(maf$Tumor_Sample_Barcode))
    genes <- sort(unique(maf$Hugo_Symbol))
    vclasses <- sort(unique(maf$Variant_Classification))

    ## Reset row names for clean storage
    rownames(maf) <- NULL

    obj <- new("MafData",
        variants        = maf,
        samples         = samples,
        genes           = genes,
        variant_classes = vclasses,
        source          = source_label
    )

    if (verbose) {
        message(sprintf(
            "Parsed MAF: %d variants across %d samples and %d genes",
            nrow(maf), length(samples), length(genes)))
        message(sprintf(
            "  Variant classes: %s",
            paste(vclasses, collapse = ", ")))
    }

    validObject(obj)
    obj
}


# =============================================================================
# Internal: file reading
# =============================================================================

#' Read a MAF File from Disk
#'
#' Uses data.table::fread for speed. Handles comment lines and gzip.
#'
#' @param path Character file path.
#' @return A data.frame.
#' @keywords internal
.readMafFile <- function(path) {
    if (!file.exists(path)) {
        stop("MAF file not found: ", path, call. = FALSE)
    }

    ## fread handles .gz transparently and skips # comment lines
    ## but MAF comment lines use # prefix which fread doesn't skip by default
    tryCatch({
        dt <- data.table::fread(
            path,
            sep = "\t",
            header = TRUE,
            stringsAsFactors = FALSE,
            showProgress = FALSE,
            ## Skip version header lines (e.g., "#version 2.4")
            skip = .countCommentLines(path)
        )
        as.data.frame(dt)
    }, error = function(e) {
        stop("Failed to read MAF file: ", path, "\n",
             conditionMessage(e), call. = FALSE)
    })
}


#' Count Leading Comment Lines in a File
#'
#' MAF files from GDC often start with comment lines like
#' \code{#version 2.4}. We need to skip these for fread.
#'
#' @param path File path.
#' @return Integer count of leading comment lines.
#' @keywords internal
.countCommentLines <- function(path) {
    ## Open connection — handle .gz transparently
    con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r")
    on.exit(close(con))

    n <- 0L
    while (TRUE) {
        line <- readLines(con, n = 1L)
        if (length(line) == 0) break
        if (!grepl("^#", line)) break
        n <- n + 1L
    }
    n
}


# =============================================================================
# Internal: maftools conversion
# =============================================================================

#' Check if an Object is a maftools MAF Object
#' @keywords internal
.isMaftoolsObject <- function(x) {
    is(x, "MAF") || (is.list(x) && "data" %in% names(x) &&
                      "Hugo_Symbol" %in% colnames(x$data))
}


#' Convert a maftools MAF Object to data.frame
#'
#' Extracts the mutation data from a maftools::read.maf() result.
#'
#' @param maf_obj A maftools MAF object.
#' @return A data.frame.
#' @keywords internal
.fromMaftools <- function(maf_obj) {
    if (!requireNamespace("maftools", quietly = TRUE)) {
        stop("maftools package is required for MAF object conversion.\n",
             "Install with: BiocManager::install('maftools')",
             call. = FALSE)
    }

    ## maftools stores mutations in @data slot (data.table)
    if (is(maf_obj, "MAF")) {
        dt <- maf_obj@data
    } else {
        dt <- maf_obj$data
    }
    as.data.frame(dt)
}
