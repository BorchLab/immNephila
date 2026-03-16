# Input extraction and standardization utilities
# Handles Seurat, SingleCellExperiment, combineTCR/combineBCR lists,
# data.frames, and data.tables as input to immNephila functions.

#' Extract immune repertoire data from diverse input types
#'
#' Accepts Seurat objects, SingleCellExperiment objects, the output of
#' \code{scRepertoire::combineTCR()} / \code{scRepertoire::combineBCR()},
#' or a plain data.frame. Uses \code{immApex::getIR()} to extract CDR3
#' sequences and V(D)J gene segments from single-cell objects and
#' scRepertoire lists.
#'
#' @param input A data.frame, data.table, Seurat object,
#'   SingleCellExperiment object, or a list from
#'   \code{combineTCR()}/\code{combineBCR()}.
#' @param chains Chain type for extraction from single-cell or
#'   scRepertoire objects: \code{"TRB"} (default), \code{"TRA"},
#'   \code{"Heavy"}, or \code{"Light"}.
#' @param group.by Optional metadata column name for grouping (passed to
#'   \code{immApex::getIR()}). When extracting from single-cell objects,
#'   this column from the cell-level metadata is carried forward as the
#'   sample identifier.
#'
#' @return A data.frame with standardised column names: \code{cdr3_aa},
#'   \code{v_gene}, and optionally \code{count}, \code{sample_id}, plus
#'   any extra metadata columns present in the source.
#' @noRd
.extract_input <- function(input,
                           chains = "TRB",
                           group.by = NULL) {

    # ----- Seurat or SingleCellExperiment ------------------------------------
    if (inherits(input, "Seurat") ||
        inherits(input, "SingleCellExperiment")) {
        ir_data <- immApex::getIR(
            input.data = input,
            chains = chains,
            sequence.type = "aa",
            group.by = group.by
        )
        # getIR with group.by returns a list split by group
        if (is.list(ir_data) && !is.data.frame(ir_data)) {
            ir_data <- .combine_grouped_ir(ir_data, group.by)
        }
        df <- .standardize_colnames(as.data.frame(ir_data))
        return(df)
    }

    # ----- combineTCR / combineBCR list (list of data.frames) ----------------
    if (is.list(input) && !is.data.frame(input)) {
        ir_data <- immApex::getIR(
            input.data = input,
            chains = chains,
            sequence.type = "aa",
            group.by = group.by
        )
        if (is.list(ir_data) && !is.data.frame(ir_data)) {
            ir_data <- .combine_grouped_ir(ir_data, group.by)
        }
        df <- .standardize_colnames(as.data.frame(ir_data))
        return(df)
    }

    # ----- data.frame / data.table -------------------------------------------
    if (is.data.frame(input)) {
        return(.standardize_colnames(as.data.frame(input)))
    }

    stop("Unsupported input type: ", paste(class(input), collapse = "/"),
         ". Expected a data.frame, Seurat object, ",
         "SingleCellExperiment object, or combineTCR/combineBCR list.",
         call. = FALSE)
}


#' Combine grouped getIR output into a single data.frame
#'
#' When \code{immApex::getIR()} is called with \code{group.by}, it
#' returns a list split by the grouping variable. This helper row-binds
#' the list elements back together, preserving the group identity as a
#' column named \code{sample_id}.
#'
#' @param ir_list Named list of data.frames from getIR.
#' @param group.by The name of the grouping column used.
#' @return A single data.frame with a \code{sample_id} column.
#' @noRd
.combine_grouped_ir <- function(ir_list, group.by = NULL) {
    nms <- names(ir_list)
    for (i in seq_along(ir_list)) {
        if (!is.data.frame(ir_list[[i]])) next
        # If getIR already has the group column, keep it;
        # otherwise add sample_id from list names
        if (is.null(group.by) || !group.by %in% names(ir_list[[i]])) {
            ir_list[[i]][["sample_id"]] <- nms[i]
        }
    }
    do.call(rbind, ir_list)
}


#' Standardise column names to immNephila conventions
#'
#' Maps alternative column names (from immApex getIR, scRepertoire,
#' AIRR format, or common usage) to the canonical column names used
#' throughout immNephila.
#'
#' @param df A data.frame.
#' @return The same data.frame with column names remapped.
#' @noRd
.standardize_colnames <- function(df) {
    col_map <- list(
        cdr3_aa   = c("cdr3_aa", "CDR3b", "cdr3", "CDR3.beta",
                       "cdr3b", "CDR3_beta", "junction_aa",
                       "CDR3.aa", "cdr3_b_aa"),
        v_gene    = c("v_gene", "v", "TRBV", "v_call", "v.gene",
                       "Vgene", "v_gene_beta", "v.segm"),
        cdr3_aa_alpha = c("cdr3_aa_alpha", "CDR3a", "cdr3a",
                           "CDR3.alpha", "CDR3_alpha",
                           "junction_aa_alpha", "cdr3_a_aa"),
        v_gene_alpha  = c("v_gene_alpha", "TRAV", "v_call_alpha",
                           "v.gene.alpha", "Vgene_alpha"),
        cdr3_aa_beta  = c("cdr3_aa_beta", "CDR3b_paired", "cdr3b_paired",
                           "CDR3.beta.paired", "junction_aa_beta",
                           "cdr3_b_aa_paired"),
        v_gene_beta   = c("v_gene_beta", "TRBV_paired", "v_call_beta",
                           "v.gene.beta", "Vgene_beta"),
        d_gene    = c("d_gene", "d", "TRBD", "d_call"),
        j_gene    = c("j_gene", "j", "TRBJ", "j_call"),
        c_gene    = c("c_gene", "c", "TRBC", "c_call"),
        count     = c("count", "counts", "clone_count", "cloneCount",
                       "frequency", "Frequency", "clonotype_count"),
        umi_alpha = c("umi_alpha", "UMI_alpha", "umi_a", "UMI_a"),
        umi_beta  = c("umi_beta", "UMI_beta", "umi_b", "UMI_b"),
        sample_id = c("sample_id", "sample.id", "patient",
                       "sample", "donor", "Sample"),
        barcode   = c("barcode", "cell_id", "cell.id")
    )

    current <- colnames(df)
    new_names <- current
    all_canonicals <- names(col_map)

    for (canonical in all_canonicals) {
        # Skip if the canonical name already exists
        if (canonical %in% current) next
        for (alt in col_map[[canonical]]) {
            idx <- which(current == alt)
            if (length(idx) > 0) {
                # Don't rename if this alternative is itself a canonical name
                # that exists in the data (e.g., don't rename "v_gene_beta"
                # to "v_gene" when "v_gene_beta" is its own canonical and
                # paired-chain columns are present)
                if (alt %in% all_canonicals && alt %in% current) next
                new_names[idx[1]] <- canonical
                break
            }
        }
    }

    colnames(df) <- new_names
    df
}


#' Check whether input requires getIR extraction
#'
#' Returns TRUE for Seurat, SingleCellExperiment, or scRepertoire
#' list objects.
#'
#' @param input Any R object.
#' @return Logical.
#' @noRd
.needs_extraction <- function(input) {
    inherits(input, "Seurat") ||
        inherits(input, "SingleCellExperiment") ||
        (is.list(input) && !is.data.frame(input))
}
